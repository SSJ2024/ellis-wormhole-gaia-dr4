"""Phase 16 locked novel-draw transfer. Original Phase 15R archives untouched."""
import argparse,concurrent.futures as cf,hashlib,json,time,traceback,warnings
from pathlib import Path
import numpy as np,pandas as pd
import dev_fit as F
import phase8_detector as P8
import phase11_simulate as S11
import phase12_galactic_sim as G12
import phase13_detector as P13
import phase13_fitter as UW
import phase15_detector as P15
import phase16_identifiability as P16
from phase6_wide import Wide
from phase4_physics import theta_mas,MAS,PC,RSUN
from phase6_develop import draw_until
from phase14_calibrate import atomic_csv,sha
ROOT=F.ROOT;V=ROOT/'03_validation/phase16/blind'
NAMESPACE='phase16-independent-draws-20261228-v1'
N_TRIALS=30
warnings.filterwarnings('ignore',category=RuntimeWarning)
def rng(sid,key):
 return np.random.default_rng(int.from_bytes(hashlib.sha256(f'{NAMESPACE}:{sid}:{key}'.encode()).digest()[:8],'big'))
def eligible():
 prior={'4700349128558770560'}
 for p in sorted((ROOT/'03_validation').rglob('*.csv')):
  if (ROOT/'03_validation/phase16') in p.parents or not ('draw' in p.name or p.name=='simulation_cadences.csv'):continue
  try:prior.update(pd.read_csv(p,dtype={'source_id':str},usecols=['source_id']).source_id.dropna())
  except ValueError:continue
 dev=set(pd.read_csv(ROOT/'03_validation/phase15/cadences.csv',dtype={'source_id':str}).source_id)
 dev.update(pd.read_csv(ROOT/'03_validation/phase14/draws.csv',dtype={'source_id':str}).source_id)
 dev.add('4700349128558770560')
 out=[]
 for k in ('phase12','phase13_holdout','phase13_hunt'):
  d=ROOT/'01_data'/k;x=pd.read_csv(d/'sample.csv',dtype={'source_id':str})
  x=x.loc[x.source_id.map(lambda sid:all((d/'derived'/sid/name).exists() for name in ('astrometry_ccd.csv','photometry_transit.csv','astrometry_transit.csv')))&~x.source_id.isin(dev)].copy()
  x=x[~x.previously_seen.astype(bool)]
  x['data_dir']='01_data/'+k
  x['prior_injection']=x.source_id.isin(prior)
  out.append(x)
 t=pd.concat(out,ignore_index=True).drop_duplicates('source_id')
 # No previous injection draws for variable-background group, audited by exact IDs.
 v=t[t.group.isin(['classified','unclassified'])&~t.prior_injection].copy()
 # Stable transfer deliberately uses prior injection cadences, but excludes P14/P15.
 s=t[t.group.eq('stable')].copy()
 def rank(x,n):
  x=x.sort_values(['field','group','random_index','source_id']).copy()
  x['rank']=x.groupby(['field','group']).cumcount()
  return x.sort_values(['rank','field','group','random_index','source_id']).head(n)
 v=rank(v,80);v['origin']='archived_variable_no_prior_draw';s=rank(s,40);s['origin']='archived_stable_transfer'
 assert len(v)==80 and len(s)==40
 cad=pd.concat([v,s],ignore_index=True)
 assert cad.source_id.is_unique and not set(cad.source_id)&dev
 (V/'previous_draw_ids.txt').write_text('\n'.join(sorted(prior))+'\n')
 (V/'excluded_development_ids.txt').write_text('\n'.join(sorted(dev))+'\n')
 return cad
def build(cad=None):
 if cad is None:cad=eligible()
 rows=[]
 for rec in cad.to_dict('records'):
  sid=rec['source_id'];F.D=ROOT/rec['data_dir'];p,a=F.load(sid);l,b=G12.gal_lb(rec['ra'],rec['dec'])
  meta=dict(source_id=sid,field=rec['field'],group=rec['group'],origin=rec['origin'],data_dir=rec['data_dir'],gal_l=l,gal_b=b)
  def phys(k,key):return G12.physical_draw(rng(sid,key),p,rec,k,l,b,theta_mas,MAS,PC,RSUN,draw_until)
  def nuis(fam,key):return S11.nuisance(rng(sid,key),p,a,'scan_correlated' if fam=='scan_correlated_h3' else fam)
  def add(trial,truth,suite,z,sec='',q=None):
   rows.append(dict(**meta,trial=trial,truth=truth,suite=suite,secondary_truth=sec,**z,**{'second_'+k:v for k,v in (q or {}).items()}))
  for k in (4,5,6):
   z=phys(k,f'physical_{k}');add(f'r{k}_ellis','ellis','signal',z);add(f'r{k}_point','point','canonical',z)
  for fam in G12.FAMILIES:add(fam,fam,'canonical',nuis(fam,fam))
  for k in (4,5,6):
   for h in (2,3):
    sec='scan_correlated' if h==2 else 'scan_correlated_h3';key=f'point_r{k}_scan{h}'
    add(key,'point','compound',phys(k,key+'_physical'),sec,nuis(sec,key+'_scan'))
  for j in range(2):
   key=f'eclipse_visit_{j}';add(key,'eclipse_blend','compound',nuis('eclipse_blend',key+'_primary'),'visit_artifact',nuis('visit_artifact',key+'_secondary'))
  for h in (2,3):
   sec='scan_correlated' if h==2 else 'scan_correlated_h3';key=f'multivisit_scan{h}'
   add(key,'multivisit_confound','compound',nuis('multivisit_confound',key+'_primary'),sec,nuis(sec,key+'_secondary'))
  key='multivisit_visit';add(key,'multivisit_confound','compound',nuis('multivisit_confound',key+'_primary'),'visit_artifact',nuis('visit_artifact',key+'_secondary'))
  add('multivisit_replica','multivisit_confound','stress_extra',nuis('multivisit_confound','replica'))
  # Four unseen model-mismatch families; parameters frozen, no use of scores.
  for key in ('asym_multivisit','asym_multivisit_scan'):
   u=rng(sid,key+'_shape');z=nuis('multivisit_confound',key)
   z.update(left_scale=u.uniform(.4,1.5),right_scale=u.uniform(.4,1.5),left_width=u.uniform(.6,1.4),right_width=u.uniform(.6,1.4),al_width_scale=u.uniform(.5,1.5))
   add(key,'asym_multivisit','novel_stress',z,'scan_correlated_h3' if key.endswith('scan') else '',nuis('scan_correlated_h3',key+'_scan') if key.endswith('scan') else None)
  key='multivisit_common_visit';z=nuis('multivisit_confound',key);u=rng(sid,key+'_cov')
  z.update(jitter_mas=u.uniform(.15,.8),jitter_seed=int(u.integers(1,2**31-1)))
  add(key,'multivisit_common_visit','novel_stress',z)
  key='photocentre_blend';z=nuis('multivisit_confound',key);u=rng(sid,key+'_blend')
  z.update(blend_frac=u.uniform(.2,.8),separation_mas=u.uniform(1,30))
  add(key,'photocentre_blend','novel_stress',z)
 d=pd.DataFrame(rows);assert len(d)==len(cad)*N_TRIALS and (d.truth=='ellis').sum()==len(cad)*3 and not d.duplicated(['source_id','trial']).any()
 atomic_csv(cad,V/'cadences.csv');atomic_csv(d,V/'draws.csv')
 (V/'draws_manifest.json').write_text(json.dumps(dict(sources=len(cad),draws=len(d),sha256=sha(V/'draws.csv'),cadences_sha256=sha(V/'cadences.csv')),indent=2)+'\n')
def signals(s,c,r):
 truth=r['truth'];t=c.t.to_numpy();ang=np.cos(r.get('orientation',0))*c.sin.to_numpy()+np.sin(r.get('orientation',0))*c.cos.to_numpy()
 if truth=='asym_multivisit':
  t0,w=r['t0'],r['width'];k=lambda t,center,wd:np.exp(-.5*((t-center)/wd)**2)
  ratio=1+r['central_amp']*k(s.tp,t0,w)-r['dip_depth']*(r['left_scale']*k(s.tp,t0-2*w,w*r['left_width'])+r['right_scale']*k(s.tp,t0+2*w,w*r['right_width']))
  shift=r['offset_amp_mas']*k(t,t0+r['al_offset'],w*r['al_width_scale'])*ang
 elif truth=='multivisit_common_visit':
  ratio,shift=G12.gen_signal(s,c,{**r,'truth':'multivisit_confound'},S11,P8);g=P8.visits(s.a);j=np.random.default_rng(int(r['jitter_seed'])).normal(0,r['jitter_mas'],len(np.unique(g)))
  shift=shift+j[P8.match(g,s.a.transit_id,c.transit_id)]
 elif truth=='photocentre_blend':
  t0,w=r['t0'],r['width'];k=lambda t,center:np.exp(-.5*((t-center)/w)**2)
  delta=lambda t:r['central_amp']*k(t,t0)-r['dip_depth']*(k(t,t0-2*w)+k(t,t0+2*w))
  ratio=1+delta(s.tp);dt=delta(t);shift=r['separation_mas']*(1-r['blend_frac'])*dt/(1+dt)*ang
 else:ratio,shift=G12.gen_signal(s,c,r,S11,P8)
 return ratio,shift
def arrays(s,c,r):
 ratio,shift=signals(s,c,r)
 if isinstance(r['secondary_truth'],str) and r['secondary_truth']:
  rr={k[7:]:v for k,v in r.items() if k.startswith('second_')}
  x,y=signals(s,c,{**rr,'truth':r['secondary_truth']});ratio=ratio+x-1;shift=shift+y
 assert np.isfinite(ratio).all() and (ratio>0).all() and np.isfinite(shift).all()
 f=s.ft+s.fbase*(ratio-1);al=P8.convert_shift(c,shift,s.a.transit_id);w=s.wa+al
 return dict(ratio=ratio,ccd_shift=shift,G_flux=f,AL=w,al_shift=al)
def worker(job):
 sid,records,deadline=job;dat=ROOT/records[0]['data_dir'];F.D=dat
 shard=V/'shards'/f'{sid}.csv';rows=pd.read_csv(shard,dtype={'source_id':str,'trial':str},low_memory=False).to_dict('records') if shard.exists() else []
 done={r['trial'] for r in rows}
 if len(done)==len(records) or time.time()>=deadline:return sid,len(rows),0
 s=F.Search(sid,1.,1.);c=P8.ccd_data(s,dat,sid);wide=Wide(s);uw=UW.UltraWide(s,te_max=P13.TE_MAX,thmax=P13.THMAX,pie_max=P13.PIE_MAX)
 added=0
 for r in records:
  if r['trial'] in done:continue
  if time.time()>=deadline:break
  rec=dict(**r)
  try:
   a=arrays(s,c,r);ip=V/'injections'/f"{sid}_{r['trial']}.npz";ip.parent.mkdir(parents=True,exist_ok=True)
   tmp=ip.with_suffix('.tmp')
   with tmp.open('wb') as f:np.savez_compressed(f,**a)
   tmp.replace(ip);f,w,shift=a['G_flux'],a['AL'],a['ccd_shift']
   old=s.compare(f,w,'joint');q=wide.compare(f,w,old)
   ep=V/'evidence'/f"{sid}_{r['trial']}"
   z=P15.screen(s,sid,f,w,c,shift,dat,old,q,ep,uw)
   z16=P16.veto(s,sid,c,f,shift,dat,z,ep)
   rec.update({**z,**z16},injection_sha256=sha(ip),injection_path=str(ip.relative_to(ROOT)),n_transits=len(s.a))
  except Exception as exc:rec.update(p16_status='error',p16_error=repr(exc),trace=traceback.format_exc())
  rows.append(rec);atomic_csv(pd.DataFrame(rows),shard);added+=1
 return sid,len(rows),added
def main():
 ap=argparse.ArgumentParser();ap.add_argument('--draw-only',action='store_true');ap.add_argument('--workers',type=int,default=8);ap.add_argument('--budget',type=int,default=7200);a=ap.parse_args()
 if not (V/'draws.csv').exists():
  if not a.draw_only:raise ValueError('freeze draws before scoring')
  build()
 d=pd.read_csv(V/'draws.csv',dtype={'source_id':str,'trial':str});m=json.loads((V/'draws_manifest.json').read_text());assert sha(V/'draws.csv')==m['sha256'] and sha(V/'cadences.csv')==m['cadences_sha256']
 print('LOCKED',len(d),'events',d.source_id.nunique(),'cadences',flush=True)
 if a.draw_only:return
 for line in (V/'LOCK.sha256').read_text().splitlines():
  h,p=line.split(maxsplit=1);assert sha(ROOT/p)==h,p
 deadline=time.time()+a.budget
 (V/'shards').mkdir(exist_ok=True)
 with cf.ProcessPoolExecutor(max_workers=a.workers) as ex:
  jobs=[ex.submit(worker,(sid,g.to_dict('records'),deadline)) for sid,g in d.groupby('source_id',sort=False)]
  for fut in cf.as_completed(jobs):print('SOURCE',*fut.result(),flush=True)
 files=sorted((V/'shards').glob('*.csv'))
 if files:
  z=pd.concat([pd.read_csv(p,dtype={'source_id':str,'trial':str},low_memory=False) for p in files],ignore_index=True)
  assert not z.duplicated(['source_id','trial']).any();atomic_csv(z,V/'scores.csv')
  print('SCORED',len(z),'/',len(d),flush=True)
if __name__=='__main__':main()
