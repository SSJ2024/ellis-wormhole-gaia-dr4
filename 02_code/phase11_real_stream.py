"""Score locked prospective targets as public epoch products arrive, then reconcile final audit.
Scientific functions are unmodified phase10_real ingest/score; acquisition timing is scheduling only."""
import json,time,hashlib,argparse
import pandas as pd
import phase10_real as R
from dev_fit import ROOT
D=ROOT/'01_data/phase11';V=ROOT/'03_validation/phase11/real';R.D=D;R.V=V
def run():
    ap=argparse.ArgumentParser();ap.add_argument('--idle-limit-min',type=int,default=75);args=ap.parse_args()
    ip=V/'ingest.csv';sp=V/'scores.csv';fp=V/'fit_failures.csv';apath=V/'acquisition_audit.csv'
    load=lambda p:pd.read_csv(p,dtype={'source_id':str,'old_drop_transit':str,'wide_drop_transit':str},low_memory=False).to_dict('records') if p.exists() else []
    ig=load(ip);rows=load(sp);fail=load(fp);done={r['source_id'] for r in ig if r['status']!='ok'}|{r['source_id'] for r in rows+fail}
    igids={r['source_id'] for r in ig};last=time.monotonic()
    while True:
        if not (V/'batch_manifest.json').exists():time.sleep(10);continue
        logs=json.loads((V/'batch_manifest.json').read_text())
        available={}
        for rec in logs:
            for x in rec['received']:available[(x['source_id'],rec['product'])]=x
        if apath.exists():
            audit=pd.read_csv(apath,dtype={'source_id':str});ids=audit.loc[audit.has_phot.eq(True)&audit.has_ast.eq(True)&audit.previously_seen.eq(False),'source_id'].tolist()
        else:
            ids=[sid for sid,prod in available if prod=='epoch_photometry' and (sid,'epoch_astrometry') in available]
        remaining=sorted(set(ids)-done)
        if not remaining:
            if apath.exists():break
            if (time.monotonic()-last)/60>args.idle_limit_min:raise TimeoutError('No new completed data pair during fixed wait')
            time.sleep(10);continue
        for sid in remaining:
            for prod in ['epoch_photometry','epoch_astrometry']:
                x=available[(sid,prod)];p=ROOT/x['file'];assert hashlib.sha256(p.read_bytes()).hexdigest()==x['sha256']
            if sid not in igids:
                x=R.ingest(sid);ig.append(x);igids.add(sid);R.write(ip,ig,['source_id','status']);print('INGEST',sid,x['status'],flush=True)
            else:x=next(r for r in ig if r['source_id']==sid)
            if x['status']=='ok':
                q=R.score(sid)
                if 'fit_error' in q:fail.append(q);R.write(fp,fail,['source_id','fit_error']);print('REAL_FIT_ERROR',sid,q['fit_error'],flush=True)
                else:rows.append(q);R.write(sp,rows,['source_id','conditional_predictive','influence_screened']);print('REAL_SCORE',len(rows),sid,q['old_final_flag'],q['wide_after_orbit'],q['conditional_predictive'],q['influence_screened'],flush=True)
            done.add(sid);last=time.monotonic()
    R.write(ip,ig,['source_id','status']);R.write(sp,rows,['source_id','conditional_predictive','influence_screened']);R.write(fp,fail,['source_id','fit_error'])
    audit=pd.read_csv(apath,dtype={'source_id':str});audit['ingested']=audit.source_id.isin({r['source_id'] for r in ig if r['status']=='ok'});audit['scored']=audit.source_id.isin({r['source_id'] for r in rows})
    assert set(ids)==done
    audit.to_csv(V/'audit.csv',index=False)
    print('REAL COMPLETE',len(audit),'selected',sum(audit.ingested),'ingested',len(rows),'scored',flush=True)
if __name__=='__main__':run()
