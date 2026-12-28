"""Post-lock Phase17 development only: conservative point-competitor abstention."""
from pathlib import Path
import json,pandas as pd
from scipy.stats import beta
ROOT=Path(__file__).resolve().parents[1];V=ROOT/'03_validation/phase16';O=V/'boundary_development'
def decision(p16, folds):
 if not p16:return False,'inherited_rejection'
 if folds is None or len(folds)!=5 or set(folds.fold)!=set(range(5)) or folds.point_at_bound.isna().any():return False,'error'
 flags=folds.point_at_bound.astype(str).str.lower()
 if not flags.isin(['true','false']).all():return False,'error'
 if flags.eq('true').all():return False,'ambiguous_competitor_boundary'
 return True,'retained'
def score(d):
 s=pd.read_csv(d/'scores.csv',dtype={'source_id':str,'trial':str},low_memory=False)
 out=[]
 for r in s.to_dict('records'):
  p16=str(r['p16_screened']).lower()=='true';folds=None
  if p16:
   f=d/'evidence'/f"{r['source_id']}_{r['trial']}"/'p16_fold_parameters.csv'
   if f.is_file():folds=pd.read_csv(f)
  k,status=decision(p16,folds)
  out.append(dict(source_id=r['source_id'],trial=r['trial'],truth=r['truth'],origin=r['origin'],p16=p16,prototype=k,status=status,point_bound_folds=int(folds.point_at_bound.astype(str).str.lower().eq('true').sum()) if folds is not None else None))
 return pd.DataFrame(out)
def summarize(s,d):
 def row(x):
  k=int(x.prototype.sum());n=len(x);ns=x.source_id.nunique();c=x.loc[x.prototype,'source_id'].nunique()
  return dict(n=n,p16=int(x.p16.sum()),prototype=k,lost=int((x.p16&~x.prototype).sum()),rate=k/n if n else None,flagged_sources=c,n_sources=ns,upper95_source=float(beta.ppf(.95,c+1,ns-c)) if ns and c<ns else (1 if ns else None))
 e=row(s[s.truth.eq('ellis')]);n=row(s[s.truth.ne('ellis')])
 planned=len(pd.read_csv(d/'draws.csv',usecols=['trial']));err=int(s.status.eq('error').sum())
 return dict(scored=len(s),planned=planned,errors=err,ellis=e,negative=n,exploratory_gate=bool(len(s)==planned and err==0 and n['prototype']==0 and e['prototype']>0 and e['prototype']>=e['p16']/2))
def main():
 out={}
 for key,d in [('archive',V/'blind'),('R06',V/'fresh/R06'),('R01_R05',V/'fresh/R01_R05')]:
  if not (d/'scores.csv').exists():continue
  s=score(d);assert not (s.prototype&~s.p16).any();s.to_csv(O/f'{key}_scores.csv',index=False);out[key]=summarize(s,d)
 (O/'RESULTS.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
if __name__=='__main__':main()
