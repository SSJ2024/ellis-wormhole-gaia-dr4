"""Generate a separate prospective/archived transfer report from actual completed scores."""
from pathlib import Path
import pandas as pd,numpy as np,json
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT=Path(__file__).resolve().parents[1];V=ROOT/'03_validation/phase13b';R=ROOT/'04_results';D=ROOT/'01_data/phase13b_fresh';F=ROOT/'03_validation/phase13b_fresh';T=ROOT/'03_validation/phase13b_transfer'
fresh=pd.read_csv(F/'sim/injection_scores.csv',dtype={'source_id':str},low_memory=False)
trans=pd.read_csv(T/'sim/injection_scores.csv',dtype={'source_id':str},low_memory=False)
sample=pd.read_csv(D/'sample.csv',dtype={'source_id':str})
ing=pd.read_csv(F/'real/ingest.csv',dtype={'source_id':str})
acq=pd.read_csv(F/'real/acquisition_audit.csv',dtype={'source_id':str})
real=pd.read_csv(F/'real/p13b_real_scores.csv',dtype={'source_id':str},low_memory=False)
def stat(g):
    e=g[g.truth.eq('ellis')];n=g[~g.truth.eq('ellis')]
    return dict(sources=g.source_id.nunique(),events=len(g),ellis=len(e),nonellis=len(n),
                p12b_e=int(e.p12b_screened.sum()),p13b_e=int(e.p13b_screened.sum()),p13b_strict_e=int(e.p13b_strict_screened.sum()),
                p12b_ne=int(n.p12b_screened.sum()),p13b_ne=int(n.p13b_screened.sum()),
                errors=int(g.p13b_status.eq('error').sum()),unevaluable=int(g.p13b_status.eq('unevaluable').sum()))
a,b=stat(fresh),stat(trans)
boot=pd.read_csv(V/'paired_cluster_bootstrap.csv')
C=boot[boot.cohort.eq('F33-F36-new-fields')].iloc[0];B=boot[boot.cohort.eq('F25-F32-new-injections')].iloc[0]
paired=int((acq.has_phot&acq.has_ast).sum());ing_ok=int(ing.status.eq('ok').sum())
summary={'fresh_new_fields':a,'archived_cadence_transfer':b,'catalogue_planned':32,'catalogue_selected':len(sample),
         'paired':paired,'ingested_ok':ing_ok,'real_scored':len(real),'real_flags':int(real.p13b_screened.sum()),'real_errors':int(real.p13b_status.eq('error').sum()),'real_unevaluable':int(real.p13b_status.eq('unevaluable').sum()),
         'fresh_ci_pp':[float(C.ci_low_pp),float(C.ci_high_pp)],'transfer_ci_pp':[float(B.ci_low_pp),float(B.ci_high_pp)],
         'decision':'NO-GO for scale-up' if len(sample)<32 or paired<32 or a['sources']<32 or a['errors'] or a['unevaluable'] or a['p13b_ne'] or C.ci_low_pp<=0 else 'Go criteria met (still exploratory)'}
(V/'prospective_summary.json').write_text(json.dumps(summary,indent=2,default=lambda x:int(x) if isinstance(x,np.integer) else float(x))+'\n')
lines=['# Phase 13b: prospective pilot and new-injection transfer','28 December 2026 | Unreviewed. Companion to [corrective audit](Phase13b_Corrective_Audit.md).','',
       '## Acquisition and coverage',
       f'F33–F36 selection: **{len(sample)}/32** planned targets, {paired} paired epoch products, {ing_ok} ingestion-ok cadences, {a["sources"]} simulation cadences. The identical aborted catalogue queries were retried once, without source or field replacement. Missing products are not negatives. Selection and injection namespace fixed in [FRESH_LOCK.md](../03_validation/phase13b/FRESH_LOCK.md).',
       f'The first five new cadences returned 7/15 corrected Ellis recoveries versus 5/15 P12b, with 0/55 non-Ellis flags (70 events). First-batch draw and score evidence retained separately before any extension.',
       '', '## Results', '| Cohort | Cadences | Events | P12b Ellis | P13b Ellis | P13b non-Ellis | Errors / unevaluable |','|---|---:|---:|---:|---:|---:|---:|']
for label,i in [('F33–F36 new fields',a),('F25–F32 new injections on archived cadences',b)]:
 lines.append(f'| {label} | {i["sources"]} | {i["events"]} | {i["p12b_e"]}/{i["ellis"]} | {i["p13b_e"]}/{i["ellis"]} | {i["p13b_ne"]}/{i["nonellis"]} | {i["errors"]} / {i["unevaluable"]} |')
lines += ['',f'Strict complete-ablation recovery was {a["p13b_strict_e"]}/{a["ellis"]} and {b["p13b_strict_e"]}/{b["ellis"]}, respectively. {len(real)} actual new sources scored, {int(real.p13b_screened.sum())} flags; they are unlabeled, not true negatives.',
          f'Paired source-cluster bootstrap: new fields {C.delta_pp:+.2f} percentage points (95% CI {C.ci_low_pp:+.2f} to {C.ci_high_pp:+.2f}); archived cadence transfer {B.delta_pp:+.2f} pp (95% CI {B.ci_low_pp:+.2f} to {B.ci_high_pp:+.2f}).',
          '', '![Transfer recovery](phase13b/Phase13b_Prospective_Recovery.png)','',
          '## Scope and decision',
          'The F25–F32 archived-cadence transfer used 16 previously real-scored but previously unsimulated cadences, fixed two lowest random_index per field and fresh locked injection seeds. AP XP absent in the archived hunt catalogue, so the original Galactic and stellar-radius fallback prior was used; it is not directly the same sample as the F13–F24 validation. It does not constitute new sky observations.',
          f'**{summary["decision"]}.** Positive point estimates and zero false flags are encouraging, but the small source-cluster sample, missing acquisition, and/or confidence interval including zero prevent a survey-scale decision. The combined or per-event zero flag counts do not establish an unbiased Gaia population false-positive rate. No wormhole discovery is claimed.',
          '', '## Reproduction',
          'Use v0.13.0 prerequisite archives, Phase 13b code and the new transfer/fresh evidence ZIPs. The archives retain Gaia DataLink catalogue, raw epoch products, derived tables, injection draws and NPZ arrays, per-transit predictions, optimizer results, score shards and acquisitions/logs. Verify SHA-256 manifests before extraction. Run phase13b_verify_new.py to reconstruct completed injections and check held-out prediction arithmetic. Use phase13b_fresh_real.py for unlabeled real scoring; remaining requests can be resumed using phase13b_acquire.py and phase13b_extend_fresh.py without replacing existing draws.',
          '', 'Data credit: ESA/Gaia/DPAC.']
(R/'Phase13b_Independent_Transfer_Report.md').write_text('\n'.join(lines)+'\n')
plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False,'savefig.dpi':180})
fig,ax=plt.subplots(figsize=(8.5,4.8));x=np.arange(2);width=.28
for j,(key,label,color) in enumerate([('p12b_e','P12b','#8595ac'),('p13b_e','P13b','#087c83')]):
 counts=[a[key],b[key]];ns=[a['ellis'],b['ellis']]
 bars=ax.bar(x+(j-.5)*width,[100*k/n for k,n in zip(counts,ns)],width,label=label,color=color);ax.bar_label(bars,labels=[f'{k}/{n}' for k,n in zip(counts,ns)],padding=4)
ax.set_xticks(x,[f'New Gaia fields\n{a["sources"]} cadences',f'Archived cadence transfer\n{b["sources"]} cadences']);ax.set_ylabel('Ellis recovery (%)');ax.legend(frameon=False);ax.set_ylim(0, max(60,100*a['p13b_e']/a['ellis']+12));ax.grid(axis='y',alpha=.2);ax.set_title('Separate matched transfer cohorts')
fig.tight_layout();fig.savefig(R/'phase13b/Phase13b_Prospective_Recovery.png');plt.close(fig)
print(json.dumps(summary,indent=2,default=lambda x:int(x) if isinstance(x,np.integer) else float(x)))
