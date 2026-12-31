"""Bulk DataLink transport. Split only identifiers and preserve opaque CSV row bytes.
Actual signal values are not interpreted by this module."""
from __future__ import annotations
import csv, io, json, pathlib, zipfile
from concurrent.futures import ThreadPoolExecutor
import phase25_cadence as C
import phase25_metadata as P
import phase28_stage_a as A28
import phase30_stage_b as B30
import phase32_common as C32

KINDS={'EPOCH_ASTROMETRY':('gaia_al',B30.AA_SAFE),'EPOCH_PHOTOMETRY':('gaia_g',B30.PP_SAFE)}
GAIA_BULK_BATCH_SIZE=2

def bulk_url(ids,kind):
    return C.url(C.GAIA_DATA,ID=','.join(ids),RELEASE='Gaia DR4',FORMAT='CSV',DATA_STRUCTURE='DATAMODEL_GAIA',RETRIEVAL_TYPE=kind,USE_ZIP_ALWAYS='true')

def split_payload(data,ids,allow):
    """Accept combined CSV or ZIP CSV. Verify exact IDs and transit uniqueness.
    No floating point conversion and no signal-column access."""
    files=[]
    if zipfile.is_zipfile(io.BytesIO(data)):
        with zipfile.ZipFile(io.BytesIO(data)) as z:
            for info in z.infolist():
                if info.is_dir():continue
                if info.file_size>64_000_000:raise ValueError('zip member cap')
                if info.filename.lower().endswith('.csv'):files.append(z.read(info))
                elif not info.filename.lower().endswith(('.txt','.xml','.md')):raise ValueError('unexpected archive member')
    else:files=[data]
    buckets={s:[] for s in ids};seen=set();head=None
    for file in files:
        lines=[ln for ln in file.splitlines() if ln and not ln.startswith(b'#')]
        if not lines:raise ValueError('empty CSV')
        hdr=next(csv.reader([lines[0].decode('utf-8-sig')]))
        if not set(allow)<=set(hdr) or 'source_id' not in hdr or 'transit_id' not in hdr:raise ValueError('schema mismatch')
        if head is None:head=hdr
        if hdr!=head:raise ValueError('inconsistent CSV headers')
        si=hdr.index('source_id');ti=hdr.index('transit_id')
        for ln in lines[1:]:
            vals=next(csv.reader([ln.decode('utf-8')]))
            if len(vals)!=len(hdr):raise ValueError('malformed row')
            sid=vals[si].strip();tid=vals[ti].strip()
            if sid not in buckets or not sid.isdigit() or not tid.isdigit() or (sid,tid) in seen:raise ValueError('foreign or duplicate exact source/transit')
            seen.add((sid,tid));buckets[sid].append(ln)
    if head is None or any(not v for v in buckets.values()):raise ValueError('missing exact expected source')
    # source-specific rows preserved byte-for-byte; header reserialized (identical standard names)
    return {sid:(','.join(head)+'\n').encode()+b'\n'.join(v)+b'\n' for sid,v in buckets.items()}

def materialize(raw_dir,meta,tag,payload,parent,parent_info):
    path=raw_dir/f"{meta['field']}_{meta['gaia_source_id']}_{tag}.response"
    r={'http':200,'sha256':P.hashb(payload),'bytes':len(payload),'derived_from_bulk':parent,'parent_sha256':parent_info['sha256'],'source_id':meta['gaia_source_id'],'url':parent_info['url'],'request_data':parent_info.get('request_data')}
    path.write_bytes(payload);path.with_suffix('.json').write_text(json.dumps(r,indent=2)+'\n')

def retrieve(out,cohort,offline=False,workers=4):
    out=pathlib.Path(out);raw_dir=out/'raw_gaia';raw_dir.mkdir(exist_ok=True)
    bulk=A28.RawP28(out/'raw_gaia_bulk',offline=offline)
    direct=A28.RawP28(raw_dir,offline=offline)
    decisions=[]
    def batch(group,key,kind):
        ids=[m['gaia_source_id'] for m in group];tag,allow=KINDS[kind]
        uri=bulk_url(ids,kind)
        data,info=bulk.get(key,uri,timeout=90,accept='application/zip,text/csv,*/*')
        if info.get('http') in (None,429,502,503,504):
            key=key+'_r1';data,info=bulk.get(key,uri,timeout=90,accept='application/zip,text/csv,*/*')
        if info.get('http')==200 and not info.get('error'):
            try:
                parts=split_payload(data,ids,allow)
                for m in group:materialize(raw_dir,m,tag,parts[m['gaia_source_id']],key,info)
                return [{'source_id':s,'kind':kind,'transport':'BULK_OK','status':'OK','parent_key':key} for s in ids],True
            except Exception as e:
                reason=f'BULK_SCHEMA_OR_MEMBERSHIP:{e}'
        else:reason=f"BULK_HTTP_{info.get('http')}"
        return [{'source_id':s,'kind':kind,'transport':'BULK_ATTEMPT_FAILED','status':reason,'parent_key':key} for s in ids],False
    # A two-ID probe for each product; if supported use <=25 ID chunks.
    supported={}
    for kind in KINDS:
        d,ok=batch(cohort[:2],f'probe_datamodel_{KINDS[kind][0]}',kind);decisions.extend(d);supported[kind]=ok
    def work(m,kind):
        sid=m['gaia_source_id'];tag,allow=KINDS[kind]
        rows,st=B30.fetch_gaia_epoch(direct,m['field'],sid,kind,allow)
        # Explicit status of complete product; no measured column parsed.
        return {'source_id':sid,'kind':kind,'transport':'PER_ID_FALLBACK','status':st,'parent_key':''}
    jobs=[];fallback=[]
    for kind in KINDS:
        start=2 if supported[kind] else 0
        for i in range(start,len(cohort),GAIA_BULK_BATCH_SIZE):
            group=cohort[i:i+GAIA_BULK_BATCH_SIZE]
            if supported[kind]:jobs.append((group,f'bulk{GAIA_BULK_BATCH_SIZE}_{KINDS[kind][0]}_{i:05}',kind))
            else:fallback.extend((m,kind) for m in group)
    def run_bulk(job):
        group,key,kind=job
        d,ok=batch(group,key,kind)
        return d,[] if ok else [(m,kind) for m in group]
    with ThreadPoolExecutor(max_workers=workers) as ex:
        for d,miss in ex.map(run_bulk,jobs):decisions.extend(d);fallback.extend(miss)
    with ThreadPoolExecutor(max_workers=workers) as ex:
        decisions.extend(ex.map(lambda mk:work(*mk),fallback))
    P.csv_write(out/'gaia_transport.csv',decisions,['source_id','kind','transport','status','parent_key'])
    return decisions

def read_source(raw,field,sid,kind,allow):
    tag=KINDS[kind][0];stem=f'{field}_{sid}_{tag}'
    try:path=C32.resolve_receipt_path(raw.path,stem);info=json.loads(path.with_suffix('.json').read_text());data=path.read_bytes()
    except (FileNotFoundError,ValueError):return [],'NO_RECEIPT'
    if info.get('http')!=200 or info.get('error') or P.hashb(data)!=info.get('sha256'):return [],'INVALID_RECEIPT'
    rows,st=B30.csv_rows_allowlist(data,allow)
    if st=='OK' and (not rows or any(x['source_id']!=sid for x in rows)):return [],'SOURCE_ID_MISMATCH_OR_EMPTY'
    return rows,st
