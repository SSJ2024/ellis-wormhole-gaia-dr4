"""Resume a locked Phase 33 batch using small Gaia bulk and single-cone ZTF object metadata.
Never scores real or simulated signals. Fresh round keys preserve failures and successful receipts.
"""
from __future__ import annotations
import argparse
import csv
import json
import pathlib
import re
from concurrent.futures import ThreadPoolExecutor
from decimal import Decimal

import phase25_metadata as P
import phase28_stage_a as A
import phase28_stage_b as B28
import phase33_receipts as V
import phase33_transport as T
import phase33_ztf_bulk as Z
import phase33_hats as H


def valid_gaia(root, m, kind):
    raw = A.RawP28(root/'raw_gaia', offline=True)
    return T.read_source(raw, m['field'], m['gaia_source_id'],kind,T.KINDS[kind][1])[1]=='OK'


def put_view(root, dirname, stem, data, receipt):
    """Preserve original failed receipt; put derived view in a resolver-visible free slot."""
    folder=root/dirname
    folder.mkdir(exist_ok=True)
    for suffix in ('','_r1','_r2','_r3','_r4','_r5'):
        p=folder/(stem+suffix+'.response')
        q=p.with_suffix('.json')
        if not p.exists() and not q.exists():
            p.write_bytes(data);q.write_text(json.dumps(dict(receipt,http=200,sha256=P.hashb(data),bytes=len(data)),indent=2)+'\n')
            return
    raise RuntimeError(f'no free resolver slot for {stem}: preserve receipts and inspect')


def retry_gaia(root, rnd, group, kind):
    tag, allow=T.KINDS[kind]
    pending=[m for m in group if not valid_gaia(root,m,kind)]
    if not pending:return
    bulk=A.RawP28(root/'raw_gaia_bulk')
    def attempt(targets,key):
        ids=[m['gaia_source_id'] for m in targets]
        b,r=bulk.get(key,T.bulk_url(ids,kind),timeout=90,accept='application/zip,text/csv,*/*')
        if r.get('http')!=200 or r.get('error'):return False
        try:parts=T.split_payload(b,ids,allow)
        except ValueError:return False
        for m in targets:
            sid=m['gaia_source_id']
            put_view(root,'raw_gaia',f"{m['field']}_{sid}_{tag}",parts[sid],dict(derived_from_bulk=key,parent_sha256=r['sha256'],source_id=sid,url=r['url'],request_data=r.get('request_data')))
        return True
    for i in range(0,len(pending),T.GAIA_BULK_BATCH_SIZE):
        targets=pending[i:i+T.GAIA_BULK_BATCH_SIZE]
        key=f'{rnd}_{tag}_{targets[0]["gaia_source_id"]}'
        if not attempt(targets,key) and len(targets)>1:
            for m in targets:
                attempt([m],key+'_single_'+m['gaia_source_id'])


def object_one(raw, key, m):
    where=f"CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{float(m['gaia_ra']):.8f},{float(m['gaia_dec']):.8f},{Z.B.ZTF_RADIUS_DEG:.8f}))=1"
    rows,s=raw.tap_sync(key+'_rows',Z.TAP,'SELECT TOP 10000 '+','.join(Z.COLS)+' FROM ztf_objects_dr24 WHERE '+where,Z.COLS,maxrec=10000,retries=1)
    counts,cs=raw.tap_sync(key+'_count',Z.TAP,'SELECT COUNT(*) AS n FROM ztf_objects_dr24 WHERE '+where,['n'],maxrec=10,retries=1)
    if s!='OK' or cs!='OK' or len(counts)!=1 or Decimal(counts[0]['n'])!=len(rows) or len(rows)>=10000:raise ValueError(f'object count not reconciled: {s}/{cs}')
    ids=[r['oid'] for r in rows]
    if len(ids)!=len(set(ids)) or any(not o.isdigit() for o in ids):raise ValueError('invalid exact oid')
    if any(P.ssep(float(m['gaia_ra']),float(m['gaia_dec']),float(r['ra']),float(r['dec']))*3600>2.00005 for r in rows):raise ValueError('foreign oid')
    return ids,rows


def hats_object_one(root,key,m):
    """Archive the independent HATS catalog response, even on failure."""
    ra=float(m['gaia_ra']);dec=float(m['gaia_dec']);path=root/'raw_ztf_bulk'/(key+'.response')
    request=dict(ra=ra,dec=dec,radius_arcsec=2.)
    try:
        rows=H.objects_in_cone(ra,dec)
        data=H.object_payload(rows,ra,dec)
    except Exception as e:
        path.write_bytes(b'')
        path.with_suffix('.json').write_text(json.dumps(dict(http=None,error=repr(e),bytes=0,sha256=P.hashb(b''),transport='IRSA_DR24_HATS_OBJECT_CONE',url=H.OBJECT_URI,request_data=request),indent=2)+'\n')
        raise
    path.write_bytes(data)
    path.with_suffix('.json').write_text(json.dumps(dict(http=200,bytes=len(data),sha256=P.hashb(data),transport='IRSA_DR24_HATS_OBJECT_CONE',url=H.OBJECT_URI,request_data=request),indent=2)+'\n')
    return [r['oid'] for r in rows],rows,(key,P.hashb(data))


def retry_ztf(root,rnd,group,hats_first=False):
    direct=A.RawP28(root/'raw_ztf',offline=True)
    raw=A.RawP28(root/'raw_ztf_objects')
    bulk=A.RawP28(root/'raw_ztf_bulk')
    mapped={};failed=[];mapping=[];group_objects={};metadata_parents={};independent=set()
    for m in group:
        if Z.existing(direct,m) is not None:continue
        sid=m['gaia_source_id'];key=f'{rnd}_object_{sid}'
        ids=[];objects=[];parent=key
        if hats_first:
            try:
                ids,objects,metadata_parents[sid]=hats_object_one(root,key+'_hats_cone',m)
                if ids:independent.add(sid);parent=key+'_hats_cone'
            except Exception as e:print('HATS object cone unavailable',sid,repr(e),flush=True)
        if not ids:
            try:ids,objects=object_one(raw,key,m)
            except Exception as e:
                print('OBJECT FAILED',sid,repr(e),flush=True)
                if not hats_first:
                    try:
                        ids,objects,metadata_parents[sid]=hats_object_one(root,key+'_hats_cone',m)
                        if ids:independent.add(sid);parent=key+'_hats_cone'
                    except Exception as h:print('HATS object cone unavailable',sid,repr(h),flush=True)
        if not ids:failed.append(m);continue
        mapped[sid]=(m,ids);group_objects[sid]=objects
        mapping.extend(dict(source_id=sid,oid=o,parent=parent) for o in ids)
    wanted=[o for _,ids in mapped.values() for o in ids]
    if len(wanted)!=len(set(wanted)):raise ValueError('ambiguous OID across sources')
    parts={};heads={};parents={}
    cgi_wanted=[o for sid,(_,ids) in mapped.items() if sid not in independent for o in ids]
    for i in range(0,len(cgi_wanted),25):
        ids=cgi_wanted[i:i+25]
        key=f'{rnd}_lc_{group[0]["gaia_source_id"]}_{i//25:03}'
        try:
            h,p,k,r=Z.bulk_fetch(bulk,key,ids)
            for o in ids:parts[o]=p[o];heads[o]=h;parents[o]=(k,r['sha256'])
        except Exception as e:print('ZTF REPEATED OID FAILED',key,repr(e),flush=True)
    incomplete_oids=[o for sid,(_,ids) in mapped.items() if sid not in independent and not all(x in parts for x in ids) for o in ids]
    need_hats=list(dict.fromkeys(incomplete_oids))
    hats_records={};hats_parents={}
    for sid in sorted(independent):
        m,ids=mapped[sid];key=f'{rnd}_hats_cone_lc_{sid}'
        pp=root/'raw_ztf_bulk'/(key+'.response')
        request=dict(ra=float(m['gaia_ra']),dec=float(m['gaia_dec']),radius_arcsec=2.,object_ids=ids)
        try:
            records=H.fetch_in_cone(request['ra'],request['dec'],ids)
            payload=H.raw_payload(records,ids)
            pp.write_bytes(payload)
            pp.with_suffix('.json').write_text(json.dumps(dict(http=200,bytes=len(payload),sha256=P.hashb(payload),transport='IRSA_DR24_HATS_CONE_LC',url=H.URI,request_data=request),indent=2)+'\n')
            hats_records.update(records);hats_parents.update({o:key for o in records})
        except Exception as e:
            pp.write_bytes(b'')
            pp.with_suffix('.json').write_text(json.dumps(dict(http=None,error=repr(e),bytes=0,sha256=P.hashb(b''),transport='IRSA_DR24_HATS_CONE_LC',url=H.URI,request_data=request),indent=2)+'\n')
            print('HATS independent lightcurve cone unavailable',sid,repr(e),flush=True)
    for j in range(0,len(need_hats),25):
        subset=need_hats[j:j+25]
        try:
            records=H.fetch_by_oid(subset)
            payload=H.raw_payload(records,subset)
            key=f'{rnd}_hats_{group[0]["gaia_source_id"]}_{j//25:03}'
            pp=root/'raw_ztf_bulk'/(key+'.response');pp.write_bytes(payload)
            pp.with_suffix('.json').write_text(json.dumps(dict(http=200,bytes=len(payload),sha256=P.hashb(payload),transport='IRSA_DR24_HATS_S3',url=H.URI,request_data=subset),indent=2)+'\n')
            hats_records.update(records)
            hats_parents.update({o:key for o in records})
        except Exception as e:
            print('HATS indexed fallback unavailable',repr(e),flush=True)
    for sid,(m,ids) in mapped.items():
        if all(o in parts for o in ids) and len({heads[o] for o in ids})==1:
            b=heads[ids[0]]+b'\n'+b'\n'.join(v for o in ids for v in parts[o])+b'\n'
            put_view(root,'raw_ztf',f"{m['field']}_{sid}_ztf",b,dict(derived_from_bulk=True,parents=sorted(set(parents[o] for o in ids)),source_id=sid,oid_list=ids,collection='ztf_dr24'))
            continue
        if all(o in hats_records for o in ids):
            try:
                object_meta={o:next(x for x in group_objects[sid] if x['oid']==o) for o in ids}
                b,n=H.materialize_source(hats_records,object_meta)
                parent_keys=sorted(set(hats_parents[o] for o in ids))
                parent_rows=sorted((key,P.hashb((root/'raw_ztf_bulk'/(key+'.response')).read_bytes())) for key in parent_keys)
                if sid in independent:parent_rows.append(metadata_parents[sid])
                put_view(root,'raw_ztf',f"{m['field']}_{sid}_ztf",b,dict(derived_from_bulk=parent_keys[0],parents=parent_rows,source_id=sid,oid_list=ids,transport='IRSA_DR24_HATS_S3',rows=n))
                continue
            except Exception as e:print('HATS source materialization failed',sid,repr(e),flush=True)
        failed.append(m)
    for m in failed:
        sid=m['gaia_source_id'];key=f'{rnd}_coordinate_{sid}'
        url=Z.B.ztf_url(float(m['gaia_ra']),float(m['gaia_dec']))
        b,r=bulk.get(key,url,timeout=90)
        if r.get('http')!=200 or r.get('error'):continue
        try:
            lines=[x for x in b.decode('utf-8-sig').splitlines() if x and not x.startswith('#')]
            header=next(csv.reader([lines[0]]))
            if not set(Z.B.SAFE_ZTF_COLS)<=set(header):continue
            if any(len(v)!=len(header) for v in csv.reader(lines[1:])):continue
        except (IndexError,UnicodeError,StopIteration):continue
        put_view(root,'raw_ztf',f"{m['field']}_{sid}_ztf",b,dict(derived_from_bulk=True,parents=[(key,r['sha256'])],source_id=sid,url=url,request_data=None))
    return mapping


def prefetch_hats_batch(root,rnd,selected):
    """Scan unique HATS Parquet files once for all pending sources, preserving per-star receipts."""
    direct=A.RawP28(root/'raw_ztf',offline=True)
    bulk_dir=root/'raw_ztf_bulk';bulk_dir.mkdir(exist_ok=True)
    pending=[m for m in selected if Z.existing(direct,m) is None]
    if not pending:return []
    print(f'[HATS-BATCH] Scanning objects for {len(pending)} pending sources...',flush=True)
    obj_by_sid,obj_failed=H.objects_in_cones([(m['gaia_source_id'],float(m['gaia_ra']),float(m['gaia_dec'])) for m in pending])
    mapping=[];lc_targets=[];meta_parents={};group_objects={};mapped={}
    for m in pending:
        sid=m['gaia_source_id'];ra=float(m['gaia_ra']);dec=float(m['gaia_dec'])
        if sid in obj_failed:
            print('HATS batch object cone unavailable',sid,repr(obj_failed[sid]),flush=True)
            continue
        rows=obj_by_sid[sid];ids=[r['oid'] for r in rows]
        if not ids:continue
        key=f'{rnd}_object_{sid}_hats_batch'
        data=H.object_payload(rows,ra,dec)
        pp=bulk_dir/(key+'.response')
        pp.write_bytes(data)
        pp.with_suffix('.json').write_text(json.dumps(dict(http=200,bytes=len(data),sha256=P.hashb(data),transport='IRSA_DR24_HATS_OBJECT_CONE',url=H.OBJECT_URI,request_data=dict(ra=ra,dec=dec,radius_arcsec=2.)),indent=2)+'\n')
        meta_parents[sid]=(key,P.hashb(data));group_objects[sid]=rows;mapped[sid]=(m,ids)
        lc_targets.append((sid,ra,dec,ids))
    wanted=[o for _,_,_,ids in lc_targets for o in ids]
    if len(wanted)!=len(set(wanted)):raise ValueError('ambiguous OID across sources')
    if not lc_targets:return []
    print(f'[HATS-BATCH] Scanning light curves for {len(lc_targets)} sources ({len(wanted)} OIDs)...',flush=True)
    lc_by_sid,lc_failed=H.fetch_in_cones(lc_targets)
    ok_n=0
    for sid,ra,dec,ids in lc_targets:
        if sid in lc_failed:
            print('HATS batch LC cone unavailable',sid,repr(lc_failed[sid]),flush=True)
            continue
        recs=lc_by_sid.get(sid,{})
        if not all(o in recs for o in ids):
            print('HATS batch LC incomplete',sid,f'{len(recs)}/{len(ids)}',flush=True)
            continue
        key=f'{rnd}_hats_batch_lc_{sid}'
        payload=H.raw_payload(recs,ids)
        pp=bulk_dir/(key+'.response')
        pp.write_bytes(payload)
        pp.with_suffix('.json').write_text(json.dumps(dict(http=200,bytes=len(payload),sha256=P.hashb(payload),transport='IRSA_DR24_HATS_CONE_LC',url=H.URI,request_data=dict(ra=ra,dec=dec,radius_arcsec=2.,object_ids=ids)),indent=2)+'\n')
        try:
            m,_=mapped[sid]
            object_meta={o:next(x for x in group_objects[sid] if x['oid']==o) for o in ids}
            b,n=H.materialize_source(recs,object_meta)
            parent_rows=sorted([(key,P.hashb(payload)),meta_parents[sid]])
            put_view(root,'raw_ztf',f"{m['field']}_{sid}_ztf",b,dict(derived_from_bulk=key,parents=parent_rows,source_id=sid,oid_list=ids,transport='IRSA_DR24_HATS_S3',rows=n))
            mapping.extend(dict(source_id=sid,oid=o,parent=meta_parents[sid][0]) for o in ids)
            ok_n+=1
        except Exception as e:
            print('HATS batch materialize failed',sid,repr(e),flush=True)
    print(f'[HATS-BATCH] Completed {ok_n}/{len(pending)} sources in single Parquet pass.',flush=True)
    return mapping


def run(root,rnd,workers=4,limit=None,hats_first=False):
    root=pathlib.Path(root)
    B28.verify_sha_lock(root,'STAGE_A_LOCK.sha256')
    if (root/'STAGE_B_LOCK.sha256').exists():raise RuntimeError('Stage B already locked; do not alter inputs')
    if not re.fullmatch(r'[a-zA-Z0-9_-]+',rnd):raise ValueError('round must be a path-safe label')
    cohort=list(csv.DictReader((root/'cohort_lock.csv').open()))
    selected=cohort[:limit] if limit else cohort
    # The two archives can run concurrently, each bounded to four workers.
    import time as _t
    def gaia():
        t0=_t.monotonic()
        with ThreadPoolExecutor(max_workers=workers) as ex:
            jobs=[ex.submit(retry_gaia,root,rnd,selected[i:i+T.GAIA_BULK_BATCH_SIZE],k) for i in range(0,len(selected),T.GAIA_BULK_BATCH_SIZE) for k in T.KINDS]
            for j in jobs:j.result()
        print(f'[TIMING] gaia bulk complete in {_t.monotonic()-t0:.1f}s',flush=True)
    def ztf():
        t0=_t.monotonic();mapping=[]
        if hats_first:
            mapping.extend(prefetch_hats_batch(root,rnd,selected))
        with ThreadPoolExecutor(max_workers=workers) as ex:
            mapping.extend(r for group in ex.map(lambda g:retry_ztf(root,rnd,g,hats_first=hats_first),[selected[i:i+5] for i in range(0,len(selected),5)]) for r in group)
        print(f'[TIMING] ztf transport complete in {_t.monotonic()-t0:.1f}s',flush=True)
        return mapping
    with ThreadPoolExecutor(max_workers=2) as ex:
        g=ex.submit(gaia); z=ex.submit(ztf);g.result();mapping=z.result()
    result=V.checkpoint(root);print(json.dumps(result,indent=2),flush=True)
    if len(selected)!=len(cohort):return result
    rows=list(csv.DictReader((root/'partial_transport_status.csv').open()))
    P.csv_write(root/'gaia_transport.csv',[dict(source_id=r['source_id'],kind=k,transport='RESUME_RECEIPTS',status=r[tag],parent_key=rnd) for r in rows for k,(tag,_) in T.KINDS.items()],['source_id','kind','transport','status','parent_key'])
    P.csv_write(root/'ztf_transport.csv',[dict(source_id=r['source_id'],transport='RESUME_RECEIPTS',status=r['ztf'],parents=rnd) for r in rows],['source_id','transport','status','parents'])
    P.csv_write(root/'ztf_object_map.csv',mapping,['source_id','oid','parent'])
    if not (root/'ztf_initial_coordinate_keys.json').exists():(root/'ztf_initial_coordinate_keys.json').write_text('{}\n')
    (root/'TRANSPORT_COMPLETE.json').write_text(json.dumps(dict(round=rnd,attempted_source_ids=[m['gaia_source_id'] for m in cohort],complete=True),indent=2)+'\n')
    return result


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--out',required=True);p.add_argument('--round',required=True);p.add_argument('--workers',type=int,default=4);p.add_argument('--limit',type=int);p.add_argument('--hats-first',action='store_true');a=p.parse_args();run(a.out,a.round,a.workers,a.limit,a.hats_first)

