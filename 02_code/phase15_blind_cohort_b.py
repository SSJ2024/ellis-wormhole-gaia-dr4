"""Locked archival-stress replication, not the inaccessible original AGY B."""
import argparse, concurrent.futures as cf, hashlib, json, time, traceback, warnings
from pathlib import Path
import numpy as np
import pandas as pd
import dev_fit as F
import phase8_detector as P8
import phase11_simulate as S11
import phase12_galactic_sim as G12
import phase13_detector as P13
import phase13_fitter as UW
import phase15_detector as P15
from phase6_wide import Wide
from phase4_physics import theta_mas, MAS, PC, RSUN
from phase6_develop import draw_until
from phase14_calibrate import atomic_csv, sha
ROOT=Path(__file__).resolve().parents[1]
V=ROOT/'03_validation/phase15'
D=ROOT/'01_data/phase13_hunt'
NAMESPACE='phase15r-b-replication-20261228'
warnings.filterwarnings('ignore',category=RuntimeWarning)
def rng(sid,fam,rep=0):
    return np.random.default_rng(int.from_bytes(hashlib.sha256(f'{NAMESPACE}:{sid}:{fam}:{rep}'.encode()).digest()[:8],'big'))
def select():
    s=pd.read_csv(D/'sample.csv',dtype={'source_id':str})
    i=pd.read_csv(ROOT/'03_validation/phase13_hunt/real/ingest.csv',dtype={'source_id':str})
    prior={'4700349128558770560'}
    for p in sorted((ROOT/'03_validation').rglob('*.csv')):
        if V in p.parents or not ('draw' in p.name or p.name=='simulation_cadences.csv'):continue
        try: prior.update(pd.read_csv(p,dtype={'source_id':str},usecols=['source_id']).source_id.dropna())
        except ValueError:continue
    good=s[s.source_id.isin(i.loc[i.status.eq('ok'),'source_id'])&~s.previously_seen&~s.source_id.isin(prior)&s.group.isin(['classified','unclassified'])].copy()
    good=good.sort_values(['field','group','random_index','source_id'])
    good['rank']=good.groupby(['field','group']).cumcount()
    cad=good.sort_values(['rank','field','group','random_index','source_id']).head(120).reset_index(drop=True)
    assert len(cad)==120 and cad.source_id.is_unique and not set(cad.source_id)&prior
    cov=good.groupby(['field','group']).size().rename('eligible').reset_index().merge(cad.groupby(['field','group']).size().rename('selected').reset_index(),how='left',on=['field','group'])
    atomic_csv(cov,V/'selection_by_stratum.csv')
    (V/'excluded_previous_source_ids.txt').write_text('\n'.join(sorted(prior))+'\n')
    return cad
def build():
    cad=select();F.D=D;rows=[]
    for rec in cad.to_dict('records'):
        sid=rec['source_id'];p,a=F.load(sid);l,b=G12.gal_lb(rec['ra'],rec['dec'])
        meta=dict(source_id=sid,field=rec['field'],group=rec['group'],data_dir='01_data/phase13_hunt',gal_l=l,gal_b=b)
        def phys(k,key):return G12.physical_draw(rng(sid,key),p,rec,k,l,b,theta_mas,MAS,PC,RSUN,draw_until)
        def nuis(fam,key):return S11.nuisance(rng(sid,key),p,a,'scan_correlated' if fam=='scan_correlated_h3' else fam)
        def add(trial,truth,suite,z,sec='',q=None):
            rows.append(dict(**meta,trial=trial,truth=truth,suite=suite,secondary_truth=sec,**z,**{'second_'+k:v for k,v in (q or {}).items()}))
        for k in [4,5,6]:
            z=phys(k,f'physical_{k}')
            for truth in ['ellis','point']:add(f'r{k}_{truth}',truth,'signal' if truth=='ellis' else 'canonical',z)
        for fam in G12.FAMILIES:add(fam,fam,'canonical',nuis(fam,fam))
        for k in [4,5,6]:
            for h in [2,3]:
                sec='scan_correlated' if h==2 else 'scan_correlated_h3';key=f'point_r{k}_scan{h}'
                add(key,'point','compound',phys(k,key+'_physical'),sec,nuis(sec,key+'_scan'))
        for j in range(2):
            key=f'eclipse_visit_{j}';add(key,'eclipse_blend','compound',nuis('eclipse_blend',key+'_primary'),'visit_artifact',nuis('visit_artifact',key+'_secondary'))
        for h in [2,3]:
            sec='scan_correlated' if h==2 else 'scan_correlated_h3';key=f'multivisit_scan{h}'
            add(key,'multivisit_confound','compound',nuis('multivisit_confound',key+'_primary'),sec,nuis(sec,key+'_secondary'))
        key='multivisit_visit';add(key,'multivisit_confound','compound',nuis('multivisit_confound',key+'_primary'),'visit_artifact',nuis('visit_artifact',key+'_secondary'))
        add('multivisit_replica','multivisit_confound','stress_extra',nuis('multivisit_confound','multivisit_replica'))
    d=pd.DataFrame(rows);assert len(d)==3120 and (d.truth=='ellis').sum()==360 and not d.duplicated(['source_id','trial']).any()
    atomic_csv(cad,V/'cadences.csv');atomic_csv(d,V/'draws.csv')
    (V/'draws_manifest.json').write_text(json.dumps(dict(n_sources=len(cad),n_draws=len(d),sha256=sha(V/'draws.csv'),cadences_sha256=sha(V/'cadences.csv')),indent=2)+'\n')
def arrays(s,c,r):
    ratio,shift=G12.gen_signal(s,c,r,S11,P8)
    if isinstance(r['secondary_truth'],str) and r['secondary_truth']:
        rr={k[7:]:v for k,v in r.items() if k.startswith('second_')}
        x,y=G12.gen_signal(s,c,{**rr,'truth':r['secondary_truth']},S11,P8)
        ratio=ratio+x-1;shift=shift+y
    assert np.isfinite(ratio).all() and (ratio>0).all() and np.isfinite(shift).all()
    f=s.ft+s.fbase*(ratio-1);alshift=P8.convert_shift(c,shift,s.a.transit_id);w=s.wa+alshift
    return dict(ratio=ratio,ccd_shift=shift,G_flux=f,AL=w,al_shift=alshift)
def worker(job):
    sid,records,deadline=job;F.D=D
    shard=V/'shards'/f'{sid}.csv'
    rows=pd.read_csv(shard,dtype={'source_id':str,'trial':str},low_memory=False).to_dict('records') if shard.exists() else []
    done={r['trial'] for r in rows}
    if len(done)==len(records) or time.time()>=deadline:return sid,len(rows),0
    s=F.Search(sid,1.,1.);c=P8.ccd_data(s,D,sid);wide=Wide(s);uw=UW.UltraWide(s,te_max=P13.TE_MAX,thmax=P13.THMAX,pie_max=P13.PIE_MAX)
    added=0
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
            z=P15.screen(s,sid,f,w,c,shift,D,old,q,V/'evidence'/f"{sid}_{r['trial']}",uw)
            rec.update(z,injection_sha256=sha(ip),injection_path=str(ip.relative_to(ROOT)),n_transits=len(s.a),n_g_3sig=int((np.abs(f-s.ft)/s.sf>=3).sum()),n_al_3sig=int((np.abs(a['al_shift'])/s.sw>=3).sum()))
        except Exception as exc:rec.update(p13b_status='error',p15r_status='error',p15r_error=repr(exc),trace=traceback.format_exc())
        rows.append(rec);atomic_csv(pd.DataFrame(rows),shard);added+=1
    return sid,len(rows),added
def main():
    ap=argparse.ArgumentParser();ap.add_argument('--draw-only',action='store_true');ap.add_argument('--workers',type=int,default=8);ap.add_argument('--budget',type=int,default=3600);a=ap.parse_args()
    if not (V/'draws.csv').exists():
        if not a.draw_only:raise ValueError('Freeze draws first')
        build()
    m=json.loads((V/'draws_manifest.json').read_text());assert sha(V/'draws.csv')==m['sha256'] and sha(V/'cadences.csv')==m['cadences_sha256']
    d=pd.read_csv(V/'draws.csv',dtype={'source_id':str,'trial':str});print('LOCKED',len(d),'events',d.source_id.nunique(),'cadences',flush=True)
    if a.draw_only:return
    for line in (V/'LOCK.sha256').read_text().splitlines():
        h,p=line.split(maxsplit=1);assert sha(ROOT/p)==h,p
    cad=pd.read_csv(V/'cadences.csv',dtype={'source_id':str});deadline=time.time()+a.budget
    with cf.ProcessPoolExecutor(max_workers=a.workers) as ex:
        todo=[ex.submit(worker,(sid,d[d.source_id.eq(sid)].to_dict('records'),deadline)) for sid in cad.source_id]
        for fut in cf.as_completed(todo):print('CAL',*fut.result(),flush=True)
    files=sorted((V/'shards').glob('*.csv'))
    if files:
        sc=pd.concat([pd.read_csv(p,dtype={'source_id':str,'trial':str},low_memory=False) for p in files],ignore_index=True)
        assert not sc.duplicated(['source_id','trial']).any();atomic_csv(sc,V/'scores.csv');print('SCORED',len(sc),'/',len(d),flush=True)
if __name__=='__main__':main()
