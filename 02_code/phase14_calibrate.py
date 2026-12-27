"""Locked source-disjoint nuisance calibration, Phase 14. No detector changes."""
import argparse, concurrent.futures as cf, hashlib, json, time, traceback
from pathlib import Path
import numpy as np
import pandas as pd
import dev_fit as F
import phase8_detector as P8
import phase11_simulate as S11
import phase12_galactic_sim as G12
import phase13_detector as P13
import phase13_fitter as UW
import phase13b_detector as B
from phase6_wide import Wide
from phase4_physics import theta_mas, MAS, PC, RSUN
from phase6_develop import draw_until

ROOT=Path(__file__).resolve().parents[1]
V=ROOT/'03_validation/phase14'
D=ROOT/'01_data/phase13_hunt'
NAMESPACE='phase14-nuisance-lock-20261228'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def rng(sid,fam,rep=0):
    return np.random.default_rng(int.from_bytes(hashlib.sha256(f'{NAMESPACE}:{sid}:{fam}:{rep}'.encode()).digest()[:8],'big'))
def atomic_csv(df,p):
    p.parent.mkdir(parents=True,exist_ok=True);t=p.with_suffix('.tmp');df.to_csv(t,index=False);t.replace(p)
def check_lock():
    for name,h in json.loads((ROOT/'03_validation/phase13b/frozen_code.json').read_text()).items():
        assert sha(ROOT/'02_code'/name)==h,name
    for name,h in json.loads((ROOT/'03_validation/phase13b/FINAL_CODE_HASHES.json').read_text()).items():
        assert sha(ROOT/name)==h,name
    assert sha(V/'PROTOCOL.md')==(V/'protocol_sha256.txt').read_text().split()[0]
    assert sha(Path(__file__))==(V/'runner_sha256.txt').read_text().split()[0]
def select():
    s=pd.read_csv(D/'sample.csv',dtype={'source_id':str})
    i=pd.read_csv(ROOT/'03_validation/phase13_hunt/real/ingest.csv',dtype={'source_id':str})
    prior=set()
    for p in (ROOT/'03_validation').rglob('draws.csv'):
        if V in p.parents:continue
        d=pd.read_csv(p,dtype={'source_id':str},usecols=['source_id']);prior.update(d.source_id)
    good=s[s.source_id.isin(i.loc[i.status.eq('ok'),'source_id'])&~s.previously_seen&~s.source_id.isin(prior)].copy()
    good=good.sort_values(['field','group','random_index','source_id'])
    cov=good.groupby(['field','group']).size().rename('eligible').reset_index()
    stable=good[good.group.eq('stable')]
    var=good[good.group.isin(['classified','unclassified'])].groupby(['field','group'],sort=True).head(2)
    cad=pd.concat([stable,var]).sort_values(['field','group','random_index','source_id']).reset_index(drop=True)
    assert cad.source_id.is_unique and not set(cad.source_id)&prior
    assert len(stable)==48 and len(var)==20, (len(stable),len(var))
    cov=cov.merge(cad.groupby(['field','group']).size().rename('selected').reset_index(),how='left',on=['field','group'])
    atomic_csv(cov,V/'selection_by_stratum.csv')
    return cad
def phys(sid,rec,p,l,b,k,fam):
    return G12.physical_draw(rng(sid,fam),p,rec,k,l,b,theta_mas,MAS,PC,RSUN,draw_until)
def build():
    cad=select();F.D=D;rows=[]
    for rec in cad.to_dict('records'):
        sid=rec['source_id'];p,a=F.load(sid);l,b=G12.gal_lb(rec['ra'],rec['dec'])
        meta=dict(source_id=sid,field=rec['field'],group=rec['group'],data_dir='01_data/phase13_hunt',gal_l=l,gal_b=b)
        for fam in G12.FAMILIES:
            nr=S11.nuisance(rng(sid,fam),p,a,'scan_correlated' if fam=='scan_correlated_h3' else fam)
            rows.append(dict(**meta,trial=fam,truth=fam,suite='canonical',**nr))
        for k in G12.R_DECADES:
            z=phys(sid,rec,p,l,b,k,f'point_{k}')
            rows.append(dict(**meta,trial=f'point_{k}',truth='point',suite='canonical',**z))
        z=phys(sid,rec,p,l,b,5,'point_plus_scan_phys')
        q=S11.nuisance(rng(sid,'point_plus_scan_noise'),p,a,'scan_correlated')
        rows.append(dict(**meta,trial='point_plus_scan',truth='point_plus_scan',suite='compound',**z,**{'second_'+k:v for k,v in q.items()}))
        z=S11.nuisance(rng(sid,'eclipse_plus_visit_phys'),p,a,'eclipse_blend')
        q=S11.nuisance(rng(sid,'eclipse_plus_visit_noise'),p,a,'visit_artifact')
        rows.append(dict(**meta,trial='eclipse_plus_visit',truth='eclipse_plus_visit',suite='compound',**z,**{'second_'+k:v for k,v in q.items()}))
    d=pd.DataFrame(rows);assert len(d)==13*len(cad) and not d.duplicated(['source_id','trial']).any()
    atomic_csv(cad,V/'cadences.csv');atomic_csv(d,V/'draws.csv')
    (V/'draws_manifest.json').write_text(json.dumps(dict(n_sources=len(cad),n_draws=len(d),sha256=sha(V/'draws.csv'),cadences_sha256=sha(V/'cadences.csv')),indent=2))
def signals(s,c,r):
    if r['truth'] not in ('point_plus_scan','eclipse_plus_visit'):
        return G12.gen_signal(s,c,r,S11,P8)
    pri='point' if r['truth']=='point_plus_scan' else 'eclipse_blend'
    sec='scan_correlated_h3' if pri=='point' else 'visit_artifact'
    a,b=G12.gen_signal(s,c,{**r,'truth':pri},S11,P8)
    rr={k[7:]:v for k,v in r.items() if k.startswith('second_')}
    x,y=G12.gen_signal(s,c,{**rr,'truth':sec},S11,P8)
    return a+x-1,b+y
def arrays(s,c,r):
    ratio,shift=signals(s,c,r)
    assert np.isfinite(ratio).all() and (ratio>0).all() and np.isfinite(shift).all()
    f=s.ft+s.fbase*(ratio-1);alshift=P8.convert_shift(c,shift,s.a.transit_id);w=s.wa+alshift
    return dict(ratio=ratio,ccd_shift=shift,G_flux=f,AL=w,al_shift=alshift)
def worker(job):
    sid,records,deadline=job;F.D=D;s=F.Search(sid,1.,1.);c=P8.ccd_data(s,D,sid);wide=Wide(s)
    uw=UW.UltraWide(s,te_max=P13.TE_MAX,thmax=P13.THMAX,pie_max=P13.PIE_MAX)
    shard=V/'shards'/f'{sid}.csv'
    rows=pd.read_csv(shard,dtype={'source_id':str,'trial':str}).to_dict('records') if shard.exists() else []
    done={r['trial'] for r in rows}
    for r in records:
        if r['trial'] in done:continue
        if time.time()>=deadline:break
        rec=dict(**r)
        try:
            a=arrays(s,c,r);ip=V/'injections'/f"{sid}_{r['trial']}.npz";ip.parent.mkdir(parents=True,exist_ok=True)
            t=ip.with_suffix('.tmp')
            with t.open('wb') as out:np.savez_compressed(out,**a)
            t.replace(ip)
            f,w,shift=a['G_flux'],a['AL'],a['ccd_shift']
            old=s.compare(f,w,'joint');q=wide.compare(f,w,old)
            # Same full-data seeds as v0.13.1; P13b itself performs all remaining gates.
            z=B.screen(s,sid,f,w,c,shift,D,prev_old=old,prev_wide=q,evidence=V/'evidence'/f"{sid}_{r['trial']}",uw_obj=uw)
            rec.update(z,injection_sha256=sha(ip),injection_path=str(ip.relative_to(ROOT)),n_transits=len(s.a),n_g_3sig=int((np.abs(f-s.ft)/s.sf>=3).sum()),n_al_3sig=int((np.abs(a['al_shift'])/s.sw>=3).sum()))
        except Exception as exc:rec.update(p13b_status='error',p13b_error=repr(exc),trace=traceback.format_exc())
        rows.append(rec);atomic_csv(pd.DataFrame(rows),shard)
    return sid,len(rows),sum(r.get('p13b_status') in ['error','unevaluable'] for r in rows)
def main():
    ap=argparse.ArgumentParser();ap.add_argument('--draw-only',action='store_true');ap.add_argument('--workers',type=int,default=5);ap.add_argument('--budget',type=int,default=1200);a=ap.parse_args()
    check_lock()
    if not (V/'draws.csv').exists():build()
    m=json.loads((V/'draws_manifest.json').read_text())
    assert sha(V/'draws.csv')==m['sha256'] and sha(V/'cadences.csv')==m['cadences_sha256']
    d=pd.read_csv(V/'draws.csv',dtype={'source_id':str,'trial':str})
    print('LOCKED',len(d),'events',d.source_id.nunique(),'cadences',flush=True)
    if a.draw_only:return
    cad=pd.read_csv(V/'cadences.csv',dtype={'source_id':str})
    # Interleave strata by rank so any partial checkpoint better covers all strata.
    cad['rank']=cad.groupby(['field','group']).cumcount()
    cad=cad.sort_values(['rank','field','group'])
    deadline=time.time()+a.budget
    with cf.ProcessPoolExecutor(max_workers=a.workers) as ex:
        todo=[ex.submit(worker,(sid,d[d.source_id.eq(sid)].to_dict('records'),deadline)) for sid in cad.source_id]
        for fut in cf.as_completed(todo):
            print('CAL',*fut.result(),flush=True)
    files=sorted((V/'shards').glob('*.csv'));sc=pd.concat([pd.read_csv(p,dtype={'source_id':str,'trial':str}) for p in files],ignore_index=True)
    assert not sc.duplicated(['source_id','trial']).any();atomic_csv(sc,V/'scores.csv')
    print('SCORED',len(sc),'/',len(d),flush=True)
if __name__=='__main__':main()
