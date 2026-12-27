"""Prospective Phase8 control scoring and explicitly retrospective Phase7 flag checks."""
import concurrent.futures as cf,hashlib,json,time,argparse
import numpy as np,pandas as pd
import dev_fit as F,dev_prepare as P
from phase8_detector import ROOT,V,D,ccd_data,reference,screen
import phase6_pilot as B
B.D=D;B.R=D/'raw';B.B=D/'batches';B.C=D/'catalogue';B.V=V
from phase7_catalogue import save
PRODUCTS=['epoch_photometry','epoch_astrometry']
def score(sid):
    F.D=D;P.D=D;P.R=D/'raw';P.O=D/'derived'
    try:
        ing=P.process(sid)
        if ing['status']!='ok':return ing,None
        s=F.Search(sid,1.,1.);c=ccd_data(s,D,sid)
        r,q=reference(s,sid,s.ft,s.wa,D)
        z=screen(s,sid,s.ft,s.wa,c,np.zeros(len(c)),q,r,D,V/'real'/sid)
        return dict(**ing,fit_status='ok'),dict(source_id=sid,n_transits=len(s.p),**r,**z)
    except Exception as e:return dict(source_id=sid,status='failed',error=repr(e)),None
def dfread(p):
    return pd.read_csv(p,dtype={'source_id':str,'old_drop_transit':str,'wide_drop_transit':str}).to_dict('records') if p.exists() else []
def write(p,rows,columns):
    tmp=p.with_suffix('.tmp');(pd.DataFrame(rows) if rows else pd.DataFrame(columns=columns)).to_csv(tmp,index=False);tmp.replace(p)
def acquire():
    cat=pd.read_csv(D/'sample.csv',dtype={'source_id':str});ids=cat.loc[cat.previously_seen==False,'source_id'].tolist()
    manifest=V/'real'/'batch_manifest.json';logs=json.loads(manifest.read_text()) if manifest.exists() else []
    attempts={(sid,p):sum(sid in l['requested'] and p==l['product'] for l in logs) for sid in ids for p in PRODUCTS}
    received={(z['source_id'],l['product']) for l in logs for z in l['received']}
    ip=V/'real'/'ingest.csv';sp=V/'real'/'scores.csv';ing=dfread(ip);rows=dfread(sp);done={r['source_id'] for r in ing}
    jobs=[(ids[i:i+5],p) for i in range(0,len(ids),5) for p in PRODUCTS]
    futures={};fitted={}
    with cf.ThreadPoolExecutor(max_workers=6) as net,cf.ProcessPoolExecutor(max_workers=3) as cpu:
        for chunk,p in jobs:
            todo=[s for s in chunk if (s,p) not in received and attempts[s,p]==0]
            if todo:futures[net.submit(B.batch,(todo,p))]=(todo,p)
        retry_started=False
        while True:
            for fut in list(futures):
                if not fut.done():continue
                todo,p=futures.pop(fut);l=fut.result();logs.append(l);save(manifest,logs)
                for sid in todo:attempts[sid,p]+=1
                received|={(r['source_id'],l['product']) for r in l['received']}
            if not futures and not retry_started:
                retry_started=True
                for p in PRODUCTS:
                    todo=[s for s in ids if (s,p) not in received and attempts[s,p]<2]
                    for i in range(0,len(todo),3):
                        chunk=todo[i:i+3];futures[net.submit(B.batch,(chunk,p))]=(chunk,p)
            for sid in ids:
                if sid not in done and sid not in fitted.values() and all((sid,p) in received for p in PRODUCTS):
                    fitted[cpu.submit(score,sid)]=sid
            for fut in list(fitted):
                if not fut.done():continue
                sid=fitted.pop(fut);i,r=fut.result();ing.append(i);done.add(sid)
                if r:rows.append(r)
                write(ip,ing,['source_id','status']);write(sp,rows,['source_id','wide_after_orbit','quality_screened','predictive_screened'])
                print('REAL FIT',len(rows),sid,i['status'],r and (r['wide_after_orbit'],r['quality_screened'],r['predictive_screened']),flush=True)
            if retry_started and not futures and not fitted and all(sid in done or not all((sid,p) in received for p in PRODUCTS) for sid in ids):break
            time.sleep(.8)
    audit=[]
    for r in cat.itertuples(index=False):
        sid=r.source_id;audit.append(dict(source_id=sid,field=r.field,group=r.group,previously_seen=r.previously_seen,has_phot=(sid,'epoch_photometry') in received,has_ast=(sid,'epoch_astrometry') in received,scored=sid in {x['source_id'] for x in rows}))
    pd.DataFrame(audit).to_csv(V/'real'/'audit.csv',index=False)
    if not sp.exists():write(sp,rows,['source_id','wide_after_orbit','quality_screened','predictive_screened'])
    if not ip.exists():write(ip,ing,['source_id','status'])
    if not manifest.exists():save(manifest,[])
    print('REAL COMPLETE',len(ids),len(rows),flush=True)
def retro_one(job):
    sid,grp,dat,row=job;F.D=dat;s=F.Search(sid,1.,1.);c=ccd_data(s,dat,sid)
    q={k[5:]:v for k,v in row.items() if k.startswith('wide_')}
    result=screen(s,sid,s.ft,s.wa,c,np.zeros(len(c)),q,row,dat,V/'evidence'/f'retro_{sid}')
    return dict(source_id=sid,cohort=grp,reference_wide_delta=row['wide_delta'],reference_wide_after_orbit=row['wide_after_orbit'],**result)
def retro():
    jobs=[];p=ROOT/'03_validation/phase7'
    for grp,dat,path in [('phase7_prospective',ROOT/'01_data/phase7',p/'scores.csv'),('phase6_pilot',ROOT/'01_data/pilot',p/'retrospective/scores.csv'),('pilot_followup',ROOT/'01_data/phase7_followup',p/'pilot_followup/scores.csv')]:
        d=pd.read_csv(path,dtype={'source_id':str})
        for r in d[d.wide_after_orbit].to_dict('records'):jobs.append((r['source_id'],grp,dat,r))
    rows=[]
    with cf.ProcessPoolExecutor(max_workers=2) as ex:
        for fut in cf.as_completed([ex.submit(retro_one,j) for j in jobs]):
            z=fut.result();rows.append(z);print('RETRO',z['source_id'],z['quality_screened'],z['predictive_screened'],z['channel_pass'],z['quality_initial'],flush=True)
    pd.DataFrame(rows).to_csv(V/'retrospective_flags.csv',index=False)
if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--retro',action='store_true');a=ap.parse_args()
    (retro if a.retro else acquire)()
