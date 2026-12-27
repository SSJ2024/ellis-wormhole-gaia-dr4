"""Secondary exploratory application of development-derived dip veto to robust new-field controls."""
import pandas as pd,concurrent.futures as cf
import dev_fit as F
from holdout_fit import select_path
from dip_veto import Dips
ROOT=F.ROOT;V=ROOT/'03_validation/holdout'
def run(row):
 select_path(True);s=F.Search(row['source_id'],1.,1.);d=Dips(s);name,score=d.fit(s.ft,s.wa);gap=score[name]-row['ellis_chi2']
 return dict(source_id=row['source_id'],ellis_chi2=row['ellis_chi2'],best_dip_model=name,dip_chi2=score[name],dip_minus_ellis=gap,passes_dip_veto=bool(gap>=15),**{k+'_chi2':v for k,v in score.items()})
if __name__=='__main__':
 r=pd.read_csv(V/'scores.csv',dtype={'source_id':str});r=r[(r['mode']=='joint')&r.robust_flag];path=V/'observed_dip_veto.csv';out=[]
 if path.exists():out=pd.read_csv(path,dtype={'source_id':str}).to_dict('records')
 done={x['source_id'] for x in out};r=r[~r.source_id.isin(done)]
 with cf.ProcessPoolExecutor(max_workers=6) as ex:
  for f in cf.as_completed([ex.submit(run,row) for row in r.to_dict('records')]):
   a=f.result();out.append(a);pd.DataFrame(out).to_csv(path,index=False);print('OBSERVED VETO',a['source_id'],a['best_dip_model'],round(a['dip_minus_ellis'],2),a['passes_dip_veto'],flush=True)
