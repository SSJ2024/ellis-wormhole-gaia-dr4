"""DR24 object-only TAP crossmatch and repeated-OID lightcurve API.
No stellar signal values interpreted; source CSV views preserve opaque original rows."""
from __future__ import annotations
import csv,json,pathlib,urllib.parse,math
from concurrent.futures import ThreadPoolExecutor
import phase25_metadata as P
import phase28_stage_a as A
import phase32_stage_b as B
import phase32_common as C32
TAP='https://irsa.ipac.caltech.edu/TAP/sync'
COLS=['oid','ra','dec','filtercode','field','ccdid','qid']

def existing(raw,meta):
    stem=f"{meta['field']}_{meta['gaia_source_id']}_ztf"
    try:p=C32.resolve_receipt_path(raw.path,stem);r=json.loads(p.with_suffix('.json').read_text());b=p.read_bytes()
    except (FileNotFoundError,ValueError):return None
    if r.get('http')!=200 or r.get('error') or P.hashb(b)!=r.get('sha256'):return None
    try:
        lines=[ln for ln in b.decode('utf-8-sig').splitlines() if ln and not ln.startswith('#')];header=next(csv.reader([lines[0]]))
        if not set(B.SAFE_ZTF_COLS)<=set(header):return None
        idx={col:header.index(col) for col in B.SAFE_ZTF_COLS}
        rows=[{col:v[i].strip() for col,i in idx.items()} for v in csv.reader(lines[1:]) if len(v)==len(header)]
        return rows
    except Exception:return None

def objects(raw,key,group):
    cs=[f"1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{float(m['gaia_ra']):.8f},{float(m['gaia_dec']):.8f},{B.ZTF_RADIUS_DEG:.8f}))" for m in group]
    where=' OR '.join('('+x+')' for x in cs)
    q='SELECT TOP 10000 '+','.join(COLS)+' FROM ztf_objects_dr24 WHERE '+where+' ORDER BY oid'
    r,s=raw.tap_sync(key+'_rows',TAP,q,COLS,maxrec=10000,retries=2)
    n,ns=raw.tap_sync(key+'_count',TAP,'SELECT COUNT(*) AS n FROM ztf_objects_dr24 WHERE '+where,['n'],maxrec=10,retries=2)
    if s!='OK' or ns!='OK' or len(n)!=1 or int(n[0]['n'])!=len(r) or len(r)>=10000:raise ValueError(f'object parent incomplete {s}/{ns}')
    if len({x['oid'] for x in r})!=len(r):raise ValueError('duplicate object ID')
    mapp={m['gaia_source_id']:[] for m in group}
    for x in r:
        if not x['oid'].isdigit():raise ValueError('non-exact oid')
        matches=[m['gaia_source_id'] for m in group if P.ssep(float(m['gaia_ra']),float(m['gaia_dec']),float(x['ra']),float(x['dec']))*3600<=2.00005]
        if len(matches)!=1:raise ValueError('foreign/ambiguous oid match')
        mapp[matches[0]].append(x['oid'])
    return mapp,r

def split(data,ids):
    """Return header and original line bytes grouped by exact oid; no signal interpretation."""
    lines=[x for x in data.splitlines() if x and not x.startswith(b'#')]
    if not lines:raise ValueError('empty response')
    header=next(csv.reader([lines[0].decode('utf-8-sig')]))
    if not set(B.SAFE_ZTF_COLS)<=set(header) or 'mag' not in header:raise ValueError('missing schema')
    i=header.index('oid');bucket={x:[] for x in ids}
    for line in lines[1:]:
        a=next(csv.reader([line.decode()]))
        if len(a)!=len(header) or a[i].strip() not in bucket:raise ValueError('malformed/foreign oid')
        bucket[a[i].strip()].append(line)
    if not all(bucket.values()):raise ValueError('missing requested oid; direct fallback')
    return lines[0],bucket

def bulk_fetch(raw,key,ids):
    q=urllib.parse.urlencode([*[( 'ID',o) for o in ids],('COLLECTION','ztf_dr24'),('BAD_CATFLAGS_MASK','32768'),('FORMAT','CSV')])
    u=B.ZTF_BASE+'?'+q
    b,r=raw.get(key,u,timeout=90)
    if r.get('http') in (None,429,502,503,504):
        key+='_r1';b,r=raw.get(key,u,timeout=90)
    if r.get('http')!=200 or r.get('error'):raise ValueError(f'bulk HTTP {r.get("http")}')
    h,rows=split(b,ids)
    return h,rows,key,r

def retrieve(out,cohort,offline=False,workers=4):
    root=pathlib.Path(out);meta=A.RawP28(root/'raw_ztf_objects',offline=offline)
    bulk=A.RawP28(root/'raw_ztf_bulk',offline=offline);direct=A.RawP28(root/'raw_ztf',offline=offline)
    mapping=[];decisions=[]
    # Existing original coordinate CGI receipts retained; derived views may exist on replay.
    pending=[]
    lock=root/'ztf_initial_coordinate_keys.json'
    if lock.exists():initial=json.loads(lock.read_text())
    else:
        initial={}
        for m in cohort:
            if existing(direct,m) is not None:
                p=C32.resolve_receipt_path(direct.path,f"{m['field']}_{m['gaia_source_id']}_ztf")
                rec=json.loads(p.with_suffix('.json').read_text())
                if not rec.get('derived_from_bulk'):initial[m['gaia_source_id']]=p.stem
        lock.write_text(json.dumps(initial,indent=2)+'\n')
    for m in cohort:
        sid=m['gaia_source_id']
        if sid in initial:decisions.append(dict(source_id=sid,transport='COORDINATE_CACHED',status='OK',parents=initial[sid]))
        else:pending.append(m)
    # Parent batches based only on original cohort order; cached coordinate responses excluded.
    groups=[pending[i:i+25] for i in range(0,len(pending),25)]
    def work(it):
        k,group=it;rr=[];dd=[];todo=[]
        key=f'objects_{k:03}'
        try:
            mapp,rows=objects(meta,key,group)
        except Exception as exc:
            return [],[dict(source_id=m['gaia_source_id'],transport='OBJECT_META_FAILED',status=str(exc),parents=key) for m in group],list(group)
        for sid,oids in mapp.items():rr.extend(dict(source_id=sid,oid=o,parent=key) for o in oids)
        # All exact OIDs from the reconciled parent; group by source, no photometric ranking.
        wanted=[o for m in group for o in mapp[m['gaia_source_id']]]
        assert len(wanted)==len(set(wanted))
        store={};headers={};parents={};bad=set()
        for j in range(0,len(wanted),25):
            sub=wanted[j:j+25];bk=f'lc_{k:03}_{j//25:03}'
            try:
                h,rows,bkey,rec=bulk_fetch(bulk,bk,sub)
                for o in sub:store[o]=rows[o];headers[o]=h;parents[o]=(bkey,rec['sha256'])
            except Exception as e:bad.update(sub);print('ZTF bulk failed',bk,str(e),flush=True)
        for m in group:
            sid=m['gaia_source_id'];oids=mapp[sid]
            if not oids or any(o in bad or o not in store for o in oids) or len({headers[o] for o in oids})!=1:
                dd.append(dict(source_id=sid,transport='BULK_INCOMPLETE_OR_NO_OBJECT',status='DIRECT_FALLBACK',parents=key));todo.append(m);continue
            b=headers[oids[0]]+b'\n'+b'\n'.join(line for o in oids for line in store[o])+b'\n'
            ps=sorted(set(parents[o] for o in oids));stem=f"{m['field']}_{sid}_ztf_r4";path=direct.path/(stem+'.response')
            path.write_bytes(b);path.with_suffix('.json').write_text(json.dumps(dict(http=200,bytes=len(b),sha256=P.hashb(b),derived_from_bulk=True,parents=ps,source_id=sid,oid_list=oids,collection='ztf_dr24'),indent=2)+'\n')
            dd.append(dict(source_id=sid,transport='DR24_REPEATED_OID_BULK',status='OK',parents=';'.join(p[0] for p in ps)))
        return rr,dd,todo
    fallback=[]
    with ThreadPoolExecutor(max_workers=workers) as ex:
        for r,d,f in ex.map(work,enumerate(groups)):mapping.extend(r);decisions.extend(d);fallback.extend(f)
    def fetch(m):
        _,status=B.fetch_ztf_raw(direct,m['field'],m['gaia_source_id'],float(m['gaia_ra']),float(m['gaia_dec']))
        return dict(source_id=m['gaia_source_id'],transport='COORDINATE_FALLBACK',status=status,parents='')
    with ThreadPoolExecutor(max_workers=workers) as ex:
        decisions.extend(ex.map(fetch,fallback))
    P.csv_write(root/'ztf_object_map.csv',mapping,['source_id','oid','parent'])
    P.csv_write(root/'ztf_transport.csv',decisions,['source_id','transport','status','parents'])
    return decisions

def read_source(raw,meta):
    rows=existing(raw,meta)
    return (rows,'OK') if rows is not None else ([], 'NO_VALID_ZTF_RECEIPT')
