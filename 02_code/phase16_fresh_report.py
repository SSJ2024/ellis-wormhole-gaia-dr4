"""Separate genuinely fresh validation ledger; no pooling with archival transfer."""
from pathlib import Path
import json,pandas as pd
import phase16_verify_and_report as A
from phase14_calibrate import atomic_csv
ROOT=A.ROOT;V=ROOT/'03_validation/phase16/fresh';P=ROOT/'03_validation/phase16/acquisition'
def main():
 batches=[V/name for name in ('R06','R01_R05') if (V/name/'coverage.csv').exists()]
 if not batches and (V/'coverage.csv').exists():batches=[V]
 if not batches:
  out=dict(planned_sources=90,selected_sources=0,eligible_sources=0,scored=0,planned_eligible_trials=0,full_coverage=False,status='no paired fresh cohort')
  sample=P/'selected_full_sample.csv'
  if sample.exists():out['selected_sources']=len(pd.read_csv(sample))
  (V/'RESULTS.json').write_text(json.dumps(out,indent=2)+'\n');print(out);return
 ss=[];dd=[];cc=[];aa=[];cover=[]
 for batch in batches:
  cover.append(pd.read_csv(batch/'coverage.csv',dtype={'source_id':str}))
  if not (batch/'draws.csv').exists():continue
  cc.append(pd.read_csv(batch/'cadences.csv',dtype={'source_id':str}))
  A.D=batch
  s0,d0=A.load();audit=A.verify(s0,d0);aa.append(audit);ss.append(s0);dd.append(d0)
 if not ss:
  out=dict(planned_sources=90,selected_sources=len(pd.concat(cover)),eligible_sources=0,scored=0,planned_eligible_trials=0,full_coverage=False,status='no scored fresh cohort')
  (V/'RESULTS.json').write_text(json.dumps(out,indent=2)+'\n');print(out);return
 s=pd.concat(ss,ignore_index=True);d=pd.concat(dd,ignore_index=True);cad=pd.concat(cc,ignore_index=True);cv=pd.concat(cover,ignore_index=True)
 assert not s.duplicated(['source_id','trial']).any() and cad.source_id.is_unique and cv.source_id.is_unique
 checks={k:sum(a[k] for a in aa) for k in aa[0]}
 atomic_csv(s,V/'scores.csv');atomic_csv(d,V/'combined_draws.csv');atomic_csv(cv,V/'combined_coverage.csv')
 if (P/'selected_full_sample.csv').exists():selected_total=len(pd.read_csv(P/'selected_full_sample.csv'))
 else:selected_total=len(cv)
 groups=[('All',lambda z:pd.Series(True,index=z.index)),('Ellis',lambda z:z.truth.eq('ellis')),('Non-Ellis',lambda z:z.truth.ne('ellis'))]
 for o in sorted(d.origin.unique()):
  for k in ('Ellis','Non-Ellis'):groups.append((o+': '+k,lambda z,o=o,k=k:z.origin.eq(o)&(z.truth.eq('ellis') if k=='Ellis' else z.truth.ne('ellis'))))
 rows=[A.summary(s,d,f,k) for k,f in groups];tab=pd.DataFrame(rows);atomic_csv(tab,V/'summary.csv')
 r=dict(planned_sources=90,selected_sources=selected_total,eligible_sources=len(cad),stable_sources=int(cad.group.eq('stable').sum()),variable_sources=int(cad.group.ne('stable').sum()),prior_overlap=int(cv.previous_source_overlap.sum()),scored=len(s),planned_eligible_trials=len(d),full_planned_trials=1260,full_coverage=selected_total==len(cv)==len(cad)==90 and len(s)==1260,all=rows[0],ellis=rows[1],negative=rows[2],audit=checks,status='complete eligible pilot' if len(s)==len(d) else 'partial eligible pilot')
 r['fresh_pilot_clean']=bool(r['full_coverage'] and rows[0]['errors_unevaluable']==0 and rows[2]['p16']==0 and rows[1]['p16']>0)
 (V/'RESULTS.json').write_text(json.dumps(r,indent=2,allow_nan=False)+'\n')
 for name,mask in [('false_flags',s.truth.ne('ellis')&A.flag(s,'p16_screened')),('lost_ellis',s.truth.eq('ellis')&A.flag(s,'p15r_strict_screened')&~A.flag(s,'p16_screened'))]:
  atomic_csv(s[mask],V/f'{name}.csv')
 (V/'REPORT.md').write_text(f"""# Phase 16 separate fresh-cadence pilot

Prespecified 90 sources (60 stable / 30 variable), 14 cases per eligible source. Catalogue selected {r['selected_sources']}; {r['eligible_sources']} disjoint sources paired and ingested ({r['stable_sources']} stable, {r['variable_sources']} variable); {r['scored']}/{r['planned_eligible_trials']} eligible trials scored, out of 1,260 originally intended if all selected sources were eligible. Missing data were not negative controls.

| Outcome | P13b strict | P15R strict | Phase 16 |
|---|---:|---:|---:|
| Ellis | {r['ellis']['p13b']}/{r['ellis']['scored']} | {r['ellis']['p15r']}/{r['ellis']['scored']} | {r['ellis']['p16']}/{r['ellis']['scored']} |
| Non-Ellis | {r['negative']['p13b']}/{r['negative']['scored']} | {r['negative']['p15r']}/{r['negative']['scored']} | {r['negative']['p16']}/{r['negative']['scored']} |

This is separate from archival transfer, not pooled. Full planned coverage: {r['full_coverage']}. Zero-false-flag full pilot condition: {r['fresh_pilot_clean']}. The source cluster upper bound is {r['negative']['upper95_cluster']}; not a calibrated survey-population rate. Original A witness remains unresolved and the 10,000-source hunt remains NO-GO. Data credit: ESA/Gaia/DPAC.
""")
 print(json.dumps(r,indent=2),flush=True)
if __name__=='__main__':main()
