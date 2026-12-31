"""Phase33 deterministic northern metadata-only cohort. No epoch access."""
from __future__ import annotations
import argparse, collections, csv, hashlib, json, math, pathlib
from decimal import Decimal
from concurrent.futures import ThreadPoolExecutor
import phase25_metadata as P
import phase25_cadence as C
import phase28_stage_a as A28
import phase32_stage_a as A32
import phase32_common as C32
from scipy.spatial import cKDTree
import numpy as np

NS='phase33-northern-bulk-20261230'
LONGITUDES=tuple(i+j for j in range(0,10,2) for i in (41,51,61,71))
FIELDS={f'G{l:03d}p14':(*C32.galactic_to_icrs(l,14),l,14.) for l in LONGITUDES}
P32=pathlib.Path('03_validation/phase32/results')
RADIUS=.4
WINDOWS=A32.WINDOWS_99

def exclusions():
    with (P32/'historical_exclusions_gaia.csv').open() as f: old={r['source_id'] for r in csv.DictReader(f)}
    with (P32/'cohort_lock.csv').open() as f: p32={r['gaia_source_id'] for r in csv.DictReader(f)}
    assert len(old)==3809 and len(p32)==160 and not old&p32
    return old|p32

def field_parent(raw,field,geo):
    ra,dec,_,_=geo
    w=f"g.phot_g_mean_mag BETWEEN 13.5 AND 16.0 AND g.l BETWEEN 40 AND 80 AND g.b BETWEEN 13.6 AND 14.4 AND g.dec>10 AND 1=CONTAINS(POINT('ICRS',g.ra,g.dec),CIRCLE('ICRS',{ra:.6f},{dec:.6f},{RADIUS}))"
    q='SELECT TOP 20000 '+','.join('g.'+x for x in A32.PARENT_COLS)+' FROM gaiadr4.gaia_source AS g WHERE '+w+' ORDER BY g.source_id'
    rows,st=raw.gaia_query(field+'_parent',q,A32.PARENT_COLS,maxrec=20000)
    counts,cs=raw.gaia_query(field+'_count','SELECT COUNT(*) AS n FROM gaiadr4.gaia_source AS g WHERE '+w,['n'],maxrec=10)
    assert st.startswith('OK') and cs.startswith('OK') and len(counts)==1, (field,st,cs)
    n=int(counts[0]['n']);assert n==len(rows)<20000
    assert len({x['source_id'] for x in rows})==len(rows)
    assert all(x['source_id'].isdigit() and 40<=float(x['l'])<=80 and 13.6<=float(x['b'])<=14.4 and float(x['dec'])>10 and 13.5<=float(x['phot_g_mean_mag'])<=16 and P.ssep(float(x['ra']),float(x['dec']),ra,dec)<=RADIUS+1e-6 for x in rows)
    return rows

def query_ids(raw,key,table,columns,ids):
    assert ids and len(ids)<=100 and all(s.isdigit() for s in ids)
    q='SELECT '+','.join(columns)+' FROM '+table+' WHERE source_id IN ('+','.join(ids)+')'
    names=[x.split(' AS ')[-1] for x in columns]
    rows,status=raw.gaia_query(key,q,names,maxrec=1000)
    assert status.startswith('OK') and len(rows)<1000, (key,status)
    got={r['source_id']:r for r in rows}
    assert len(got)==len(rows) and set(got)<=set(ids)
    return got

def xyz(ra,dec):
    ra,dec=np.radians(ra),np.radians(dec)
    return np.array([np.cos(dec)*np.cos(ra),np.cos(dec)*np.sin(ra),np.sin(dec)]).T

def neighbor_rows(raw,key,batch):
    pad=(24+2)/3600
    clauses=[f"CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{float(x['ra']):.10f},{float(x['dec']):.10f},{pad:.10f}))=1" for x in batch]
    where=' OR '.join(clauses)
    q='SELECT TOP 100000 source_id,ra,dec,phot_g_mean_mag FROM gaiadr4.gaia_source WHERE '+where
    n,ns=raw.gaia_query(key,q,A32.NB_COLS,maxrec=100000)
    cc,cs=raw.gaia_query(key+'_count','SELECT COUNT(*) AS n FROM gaiadr4.gaia_source WHERE '+where,['n'],maxrec=10)
    assert ns.startswith('OK') and cs.startswith('OK') and len(cc)==1 and int(cc[0]['n'])==len(n)<100000,(key,ns,cs,len(n))
    assert len({x['source_id'] for x in n})==len(n)
    assert all(x['source_id'] in {y['source_id'] for y in n} for x in batch)
    return n

def enroll_field(raw,field,geo,excl,quota):
    rows=field_parent(raw,field,geo)
    ranked=sorted(rows,key=lambda x:hashlib.sha256(f"{NS}:{field}:{x['source_id']}".encode()).hexdigest())
    ledger=[];eligible=[]
    for rank,g in enumerate(ranked,1):
        sid=g['source_id'];pm=(C.fl(g['pmra']),C.fl(g['pmdec']))
        r=dict(field=field,sha256_order_rank=rank,sha256_key=hashlib.sha256(f'{NS}:{field}:{sid}'.encode()).hexdigest(),**g,disposition='NOT_CHECKED')
        if sid in excl:r['disposition']='HISTORICAL_EXCLUDED'
        elif not C.valid(*pm) or math.hypot(*pm)>50:r['disposition']='PM_UNKNOWN_OR_GT50'
        else:eligible.append(r)
        ledger.append(r)
    selected=[]
    for i in range(0,len(eligible),50):
        if len(selected)>=quota:break
        batch=eligible[i:i+50];key=f'{field}_b{i//50:03}'
        fm=query_ids(raw,key+'_flags','gaiadr4.all_source_flags',A32.FLAG_COLS,[r['source_id'] for r in batch])
        candidates=[]
        for r in batch:
            flag=fm.get(r['source_id'])
            if not flag:r['disposition']='FLAGS_UNKNOWN';continue
            if not flag['has_epoch_astrometry'].strip() or not flag['has_epoch_photometry'].strip():
                r['disposition']='FLAGS_UNKNOWN';continue
            if not (P.boolean(flag['has_epoch_astrometry']) is True and P.boolean(flag['has_epoch_photometry']) is True):
                r['disposition']='FLAGS_NOT_BOTH_TRUE';continue
            candidates.append(r)
        if not candidates:continue
        nb=neighbor_rows(raw,key+'_neighbors',candidates)
        tree=cKDTree(xyz([float(n['ra']) for n in nb],[float(n['dec']) for n in nb]))
        for g in candidates:
            if len(selected)>=quota:break
            sid=g['source_id'];star=dict(gaia_source_id=sid,gaia_ra=g['ra'],gaia_dec=g['dec'],gaia_g_mag=g['phot_g_mean_mag'])
            local=[nb[j] for j in tree.query_ball_point(xyz(float(g['ra']),float(g['dec'])),2*math.sin(math.radians(26/3600)/2))]
            st=C32.compute_crowding_multiradius(star,local)
            g.update({k:st[k] for k in ('f_frac_16as','n_brighter_16as','n_nbr_2as')})
            if st['f_frac_16as']<.8 or st['n_brighter_16as']!=0 or st['n_nbr_2as']!=0:
                g['disposition']='CROWDING_FAIL';continue
            g['disposition']='ENROLLED'
            selected.append(dict(field=field,sha256_order_rank=g['sha256_order_rank'],sha256_key=g['sha256_key'],**star,
                 gaia_l=g['l'],gaia_b=g['b'],gaia_ref_epoch=g['ref_epoch'],gaia_pmra=g['pmra'],gaia_pmdec=g['pmdec'],
                 gaia_ruwe=g['ruwe'],gaia_aen_mas=g['astrometric_excess_noise'],has_epoch_astrometry=True,has_epoch_photometry=True,
                 nss_number_of_pairs='',nss_multiplicity_flag=False,**st))
    for i in range(0,len(selected),100):
        batch=selected[i:i+100]
        nm=query_ids(raw,(f'{field}_nss_{i//100:03}' if quota==25 else f'{field}_nss_q{quota}_{i//100:03}'),'gaiadr4.nss_multiplicity',['source_id','number_of_pairs AS nss_number_of_pairs'],[r['gaia_source_id'] for r in batch])
        for r in batch:
            v=nm.get(r['gaia_source_id'],{}).get('nss_number_of_pairs','')
            r['nss_number_of_pairs']=v;r['nss_multiplicity_flag']=bool(v!='' and Decimal(v)>0)
    print(field,'parent',len(rows),'enrolled',len(selected),'quota',quota,flush=True)
    return selected,ledger

def write(out,name,rows,fields=None):
    fields=fields or list(dict.fromkeys(k for r in rows for k in r))
    P.csv_write(out/name,rows,fields)
def run(out,offline=False,wave=0,commission=True,workers=2,commissioning_lock=None):
    out=pathlib.Path(out);out.mkdir(parents=True,exist_ok=True);raw=A28.RawP28(out/'raw_gaia_meta',offline=offline)
    excl=exclusions();fields=list(FIELDS)[4*wave:4*wave+4];quota=25 if commission else 145
    assert len(fields)==4 and (not commission or wave==0)
    write(out,'historical_exclusions_gaia.csv',[{'source_id':s} for s in sorted(excl,key=int)])
    results={};states={}
    def task(field):
        try:return field,enroll_field(raw,field,FIELDS[field],excl,quota),'OK'
        except Exception as e:return field,([],[]),f'UNKNOWN:{type(e).__name__}:{e}'
    with ThreadPoolExecutor(max_workers=workers) as ex:
        for f,res,st in ex.map(task,fields):results[f]=res;states[f]=st;print(f,st,flush=True)
    rows=[r for f in fields for r in results[f][0]];ledger=[r for f in fields for r in results[f][1]]
    if not commission and wave==0:
        if commissioning_lock is None:raise ValueError('wave0 extension requires commissioning_lock')
        prior=list(csv.DictReader(open(commissioning_lock)))
        old={r['gaia_source_id'] for r in prior}
        for f in fields:
            expect=[r['gaia_source_id'] for r in prior if r['field']==f]
            got=[r['gaia_source_id'] for r in rows if r['field']==f][:len(expect)]
            assert expect==got,'extension prefix changed'
        rows=[r for r in rows if r['gaia_source_id'] not in old]
        for r in ledger:
            if r['source_id'] in old:r['disposition']='PREVIOUSLY_ENROLLED_COMMISSIONING'
    ids={r['gaia_source_id'] for r in rows};assert len(ids)==len(rows) and not ids&excl
    write(out,'cohort_lock.csv',rows,fields=list(rows[0]) if rows else ['field','gaia_source_id'])
    write(out,'parent_dispositions.csv',ledger,fields=list(dict.fromkeys(k for r in ledger for k in r)) if ledger else ['field','source_id','disposition'])
    windows=[dict(field=r['field'],gaia_source_id=r['gaia_source_id'],t0_tcb=t0,tE_days=te) for r in rows for t0,te in WINDOWS]
    write(out,'cohort_windows_lock.csv',windows,['field','gaia_source_id','t0_tcb','tE_days'])
    summary=dict(namespace=NS,commissioning=commission,wave=wave,quota_per_field=quota,field_status=states,field_parent_counts={f:len(results[f][1]) for f in fields},enrolled_total=len(rows),by_field=dict(collections.Counter(r['field'] for r in rows)),historical_exclusions=len(excl),source_windows_locked=len(windows),n_ruwe_gt_1p4=sum(C.fl(r['gaia_ruwe'])>1.4 for r in rows),n_nss_multiplicity=sum(r['nss_multiplicity_flag'] for r in rows),ruwe_missing=sum(not math.isfinite(C.fl(r['gaia_ruwe'])) for r in rows))
    (out/'stage_a_summary.json').write_text(json.dumps(summary,indent=2)+'\n')
    names=['historical_exclusions_gaia.csv','cohort_lock.csv','parent_dispositions.csv','cohort_windows_lock.csv','stage_a_summary.json']
    (out/'STAGE_A_LOCK.sha256').write_text(''.join(f'{P.hashb((out/n).read_bytes())}  {n}\n' for n in names))
    print(json.dumps(summary,indent=2),flush=True);return summary
if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--out',required=True);ap.add_argument('--offline',action='store_true');ap.add_argument('--wave',type=int,default=0);ap.add_argument('--extension',action='store_true');ap.add_argument('--commissioning-lock');ap.add_argument('--workers',type=int,default=2)
    a=ap.parse_args();run(a.out,a.offline,a.wave,not a.extension,a.workers,a.commissioning_lock)
