"""Render release README and ancillary reports from final verified ledgers."""
from pathlib import Path
import json,pandas as pd
ROOT=Path(__file__).resolve().parents[1];V=ROOT/'03_validation/phase16'
def frac(z,k='p16'):return f"{z[k]}/{z['scored']}"
def proto(z):return f"{z['prototype']}/{z['n']}"
def pct(x):return f'{100*x:.2f}%'
def main():
 r=json.loads((V/'RESULTS.json').read_text());e,n,f=r['ellis'],r['negative'],r['fresh_pilot'];b=json.loads((V/'boundary_development/RESULTS.json').read_text());s=b['R01_R05'];g='PASS' if s['exploratory_gate'] else 'NO-GO'
 assert r['all']['scored']==3600 and f['scored']==f['planned_eligible_trials'] and s['scored']==s['planned']
 text=f"""## Phase 16 — conditional predictive identifiability and abstention (28 December 2026)

**Status: {r['all']['scored']:,}/{r['all']['planned']:,} locked archive trials completed; technical gate {r['technical_gate']} ({sum(r['technical_conditions'].values())}/7), survey {r['survey_gate']}.** Both known Phase 15R multivisit failures abstain on retrospective replay ({r['development']['ellis_retained']}/{r['development']['ellis_prior']} earlier Ellis recoveries retained). This is a new frozen draw experiment, not a fresh all-sky hunt. No discovery claim.

- **120 archived cadence backgrounds** (40 stable transfers and 80 variables with no prior draw ID in the locally available archives); independent new draws. No overlap with Phase 14/15R cohort IDs. No threshold tuning after scoring.
- **Ellis recovery:** P13b {frac(e,'p13b')} → P15R {frac(e,'p15r')} → Phase 16 **{frac(e)} ({pct(e['rate'])})**. **Conventional flags:** P13b {frac(n,'p13b')} → P15R {frac(n,'p15r')} → Phase 16 **{frac(n)} ({pct(n['rate'])})**. {r['all']['errors_unevaluable']} errors/unevaluable; {r['audit']['arrays_reconstructed']:,} exact injection arrays independently reconstructed. Conditional visit-balanced point and tied conventional morphology; require positive predictive gap both with and without the most supportive visit.
- **Separate fresh pilot:** 90 selected disjoint catalogue targets; {f['eligible_sources']} paired/ingested ({f['stable_sources']} stable, {f['variable_sources']} variable); {f['scored']:,}/{f['full_planned_trials']:,} originally intended trials ({f['scored']:,}/{f['planned_eligible_trials']:,} eligible) scored; Ellis **{frac(f['ellis'])} ({pct(f['ellis']['rate'])})**, conventional **{frac(f['negative'])}**. Unpaired selected sources are missing, not negatives; never pool with archive transfer.
- **Residual failure:** canonical point injection on SOLARLIKE variable source `3096079956177547008/r4_point`, all five fitted point comparators at boundaries; oracle true point displacement predicts held-out AL better than Ellis. A 65,536-sample truth-independent training search did not remove the candidate. See post-lock failure analysis.
- **Separate Phase 17 development candidate (not the Phase 16 detector):** boundary-identifiability abstention, frozen before inspecting R01–R05 outcomes (underlying P16 computation had started). Retrospective archive Ellis **{proto(b['archive']['ellis'])}**, conventional **{proto(b['archive']['negative'])}**; R06 **{proto(b['R06']['ellis'])}** and **{proto(b['R06']['negative'])}**. Secondary fresh R01–R05 exploratory gate **{g}**: Ellis **{proto(s['ellis'])}**, conventional **{proto(s['negative'])}**. These are developmental and secondary transfer results, not a newly blinded validation, and do not revise Phase 16 NO-GO. Original Antigravity A/B evidence remains missing and independent representative source-level specificity is not established. No 10,000-source hunt.
- [Scientific report (PDF)](03_validation/phase16/Phase16_Validation_Report.pdf) · [Phase 16 report](03_validation/phase16/REPORT.md) · [Protocol](03_validation/phase16/PROTOCOL.md) · [Results JSON](03_validation/phase16/RESULTS.json) · [Fresh pilot](03_validation/phase16/fresh/REPORT.md) · [Failure diagnosis](03_validation/phase16/diagnostics/REPORT.md) · [Phase 17 development report](03_validation/phase16/boundary_development/REPORT.md) · [Survey readiness and next steps](03_validation/phase16/NEXT_FIX.md) · [Raw data, scores, arrays and archive hashes](archives/v0.16.0/)

"""
 prev=(ROOT/'README_PHASE15_FINAL.md').read_text();head,body=prev.split('\n',1);(ROOT/'README_PHASE16_FINAL.md').write_text(head+'\n\n'+text+body.lstrip())
 lines=['# Phase 17 boundary-identifiability development candidate','','**Not a Phase 16 result. Not an independent blinded validation. Survey NO-GO.**','',f'Frozen rule: abstain on all five inherited point boundary flags. Six unit tests passed. R01–R05: exploratory gate {g}.','', '| Cohort | P16 Ellis | Prototype Ellis | P16 conventional | Prototype conventional |', '|---|---:|---:|---:|---:|']
 for k,z in b.items():
  e,n=z['ellis'],z['negative'];lines.append(f"| {k} | {e['p16']}/{e['n']} | {proto(e)} | {n['p16']}/{n['n']} | {proto(n)} |")
 lines+=['','Archive and R06 are retrospective. Rule selection followed observation of the archive failure and recovery cost. R01–R05 was not inspected before freezing its rule; Phase 16 scoring had already commenced. This secondary transfer does not provide fresh blind confirmation. Boundary failure is ambiguity, not an ordinary-lens identification. Missing original A/B and independent source-level calibration remain. All Phase 16 outcomes are preserved separately.']
 (V/'boundary_development/REPORT.md').write_text('\n'.join(lines)+'\n')
 with (V/'REPORT.md').open('a') as out:out.write(f"\n## Post-lock diagnosis and next development candidate\nThe locked archive has one canonical point survivor, `3096079956177547008/r4_point`. See [diagnostic report](diagnostics/REPORT.md) for oracle and failed broader optimization. A separately frozen Phase 17 all-boundary abstention development test has R01–R05 exploratory gate **{g}**, {proto(s['ellis'])} Ellis and {proto(s['negative'])} conventional. This is secondary transfer, not independent blind confirmation, and does not replace the Phase 16 result. See [boundary development report](boundary_development/REPORT.md).\n")
 print('RELEASE NOTES',r['technical_gate'],f['scored'],g)
if __name__=='__main__':main()
