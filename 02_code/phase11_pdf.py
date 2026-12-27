"""Build a concise, typeset Phase11 scientific supplement from the finalized audit."""
import json,html,math
import pandas as pd
from reportlab.platypus import SimpleDocTemplate
from reportlab.lib import colors
from reportlab.lib.pagesizes import A4
import phase10_pdf as B
from phase11_report import ROOT,V,O,GATES,LABELS,NAMES,fmt,read
P=B.p;H=B.h;H2=B.h2;T=B.table;F=B.fig;PAGE=B.page
B.V=V;B.O=O
def number(x):return f'{100*x:.2f}%' if pd.notna(x) else 'n/a'
def main():
    B.story.clear();d=read(V/'truth_recovery.csv');rates=read(V/'rates_intervals.csv');boot=read(V/'paired_cluster_bootstrap.csv');rs=read(V/'real_summary.csv');s=json.loads((V/'summary.json').read_text());ver=json.loads((V/'verification.json').read_text());r=s['real']
    P('ELLIS WORMHOLE / GAIA DR4','Heading2');P('Phase 11: Large-scale calibration &amp; prospective candidate search','Title')
    P('Scientific supplement | Fixed detector validation | 27 December 2026','CaptionX')
    P('This working supplement extends the Phases 1-9 manuscript and Phase 10 supplement. The Phase 11 protocol fixed simulation, acquisition, ranking and reporting criteria before new data or scores. No astrophysical wormhole discovery or survey-scale exclusion is claimed.')
    H2('Executive results')
    rows=[]
    for co,g in d[d.origin.eq('all')].groupby('cohort'):
        e=g[g.truth.eq('ellis')].iloc[0];n=g[g.truth.ne('ellis')].sum(numeric_only=True)
        rows.append([co.title(),f"{int(g.N.sum())}/{int(g.planned.sum())}",f'{e.predictive_screened}/{e.N}',f'{e.conditional_predictive}/{e.N}',f'{e.influence_screened}/{e.N}',f'{int(n.conditional_predictive)} to {int(n.influence_screened)} / {int(n.N)}'])
    T(['Cohort','Events scored / drawn','P8 Ellis','P9 Ellis','P10 Ellis','Non-Ellis P9 to P10'],rows,[84,93,74,74,74,108])
    P(f"Prospective Gaia: {r['selected']}/{r['requested']} selected; {r['both']} paired products; {r['ingested']} ingested; {r['scored']} scored. Original/reference/P9/P10 flags: {r['old_final_flag']}/{r['wide_after_orbit']}/{r['conditional_predictive']}/{r['influence_screened']}. Missing products and failed ingest or fit do not count as negatives.")
    if any(k['status']!='complete' for k in s['cohorts'].values()):
        P('<b>Compute-limited provisional checkpoint:</b> incomplete simulation grids are reported as observed/planned; trial processing order is not randomized and unfinished draws are not negatives. The frozen remaining trials are resumable.')
    H2('Locked models and experimental units')
    P('The primary screen retains the Phase 10 visit-ablation and separate deletion-refit thresholds. Calibration comprises new matched physical draws and eight nuisance families on 64 reused Phase 10 cadences. Fresh transfer is restricted to newly acquired stable-labelled stars. The simulated truths are the added signals, not proof that underlying catalogue sources are single or non-variable.')
    P('The new challenge families are scan-angle-dependent residuals, eccentric unresolved binary photocentres, and ordinary finite-source point microlensing with a variable unresolved companion. Other nuisance families match Phase 10. These are synthetic, illustrative alternatives, not a complete Gaia pipeline or Galactic population simulation.')
    H2('Interpretation')
    P('A candidate workflow flag is not a discriminative physical proof. Multiple injections on one cadence are not independent observations. Keep preceding detector tiers and use surviving conventional simulations as failure evidence, not grounds for tuning on this test cohort.')
    P('Protocol SHA-256: '+ver['protocol_sha256'],'CaptionX')
    PAGE();H('1. Calibration recovery and nuisance flags')
    F('Phase11_Calibration_Recovery.png','Figure 1. Counts and rates across all scored cases in the repeated-cadence calibration. The nested P10 gate cannot pass a source that fails P9.',maxheight=295)
    t=d[(d.cohort=='calibration')&(d.origin=='all')]
    T(['Added signal','N','Original','Expanded','P8','P9','P10'],[[NAMES.get(x.truth,x.truth),x.N,x.old_final_flag,x.wide_after_orbit,x.predictive_screened,x.conditional_predictive,x.influence_screened] for x in t.itertuples()],[167,57,62,67,49,49,56])
    P('The Phase 10 used-cadence origin strata are retained separately in the accompanying CSV and full report. A larger repeated-cadence denominator does not establish survey-wide precision.','CaptionX')
    PAGE();H('2. Statistical precision and rare false alarms')
    F('Phase11_False_Alarm_Precision.png','Figure 2. Observed non-Ellis flags and one-sided binomial 95% upper limits. Event-level inference assumes independence which is not satisfied by repeated cadence injections; source-level clusters are still selected, not representative.',maxheight=237)
    t=rates[(rates.origin=='all')&(rates.truth=='Non-Ellis')]
    T(['Cohort','Gate','Events flagged / N','Upper 95% (events)','Clusters flagged / N','Upper 95% (clusters)'],[[x.cohort.title(),LABELS[GATES.index(x.gate)],f'{x.flags}/{x.n}',number(x.event_upper_95),f'{x.flagged_clusters}/{x.complete_clusters}',number(x.cluster_any_upper_95)] for x in t.itertuples()],[88,95,83,80,81,80])
    H2('Paired source-cluster differences (P10 minus P9)')
    idx=boot[(boot.origin=='all')&boot.contrast.str.startswith('influence')]
    T(['Cohort','Truth','Difference (pp)','95% bootstrap interval (pp)','Cadences'],[[x.cohort.title(),x.truth,f'{100*x.rate_difference:+.2f}',f'{100*x.lo:+.2f} to {100*x.hi:+.2f}',x.source_clusters] for x in idx.itertuples()],[99,87,91,160,70])
    P('The bootstrap resamples source clusters. It describes differences under the specified stress design, not an all-sky false-positive probability. Zero-width empirical bootstrap intervals are not zero risk.')
    PAGE();H('3. What zero false flags can and cannot show')
    F('Phase11_Zero_Flag_Requirements.png','Figure 3. Mathematical one-sided 95% bound after zero flags under independent Bernoulli trials. The two marked sample sizes illustrate why thousands of related injections do not replace independent trials.',maxheight=267)
    z=read(V/'zero_flag_requirements.csv')
    T(['Target upper probability','Minimum independent zero-flag trials'],[[f'{x.percent:g}%',f'{x.minimum_independent_zero_flag_trials:,}'] for x in z.itertuples()],[218,289])
    H2('The path to a defensible survey')
    P('Use independent, representative sky samples and complete acquisition accounting. Estimate sensitivity as a function of lens parameters, blending, sky position, and event sampling; calibrate source-level false alarms under realistic nuisance distributions. Correct for the number of candidates screened before claiming statistical evidence. A zero-flag synthetic benchmark does not establish observational uniqueness or exclude wormhole populations.')
    H2('Model scope')
    P('The physical lens model is the weak-field Ellis wormhole. The nuisance stress distribution is intentionally broad but not exhaustive. Important next competitors include the DPAC-like third AL scan harmonic, more physical eccentric binaries, binary gravitational lenses with caustics, and correlated instrumental noise with field-dependent calibration. No claim of first-ever theoretical or observational wormhole search is made.')
    if (O/'Phase11_Influence_Prediction.png').exists():
        PAGE();H('4. Held-out prediction and surviving conventional signals')
        F('Phase11_Influence_Prediction.png','Figure 4. Conditional flags and locked ablation/refit margins. Crossing all thresholds is an algorithmic flag, not confirmation of physical identity.',maxheight=240)
        f=read(V/'non_ellis_conditional_flags.csv')
        if len(f):
            g=f.groupby(['cohort','truth']).influence_screened.agg(['sum','count']).reset_index()
            T(['Cohort','Added non-Ellis signal','P9 flags','P10 survivors'],[[x.cohort.title(),NAMES.get(x.truth,x.truth),x.count,x.sum] for x in g.itertuples()],[103,213,88,103])
            P('Non-Ellis survivors explicitly falsify perfect rejection on the tested added-signal distribution. Their truth is known from injection, not inferred from a real sky object.')
        else:P('No non-Ellis signal reached the conditional predictive stage among scored cases.')
        if (O/'Phase11_False_Flag_Case_1.png').exists():
            PAGE();H('5. Example of a false flag')
            F('Phase11_False_Flag_Case_1.png','Figure 5. A selected high-margin non-Ellis survivor. The top two series are the known added synthetic signal, not measurements of an actual wormhole. The lower panel is the cross-fitted visit-wise improvement; red marks the nominated largest visit.',maxheight=398)
            P('The locked ablation and refit can both be satisfied by a conventional correlated signal. This supports a separate predeclared discriminator and held-out validation in the next phase, not post-hoc retuning of the present sample.')
            if (V/'oracle_corruption_diagnostic.csv').exists():
                oracle=read(V/'oracle_corruption_diagnostic.csv')
                if len(oracle):
                    T(['Known corrupted visits','Nominated visit','Matched?','After ablation','Oracle refit delta'],[[x.simulated_corrupted_visits,x.nominated_visit,x.nominated_matches_corruption,fmt(x.gain_after_nominated),fmt(getattr(x,'oracle_wide_delta',float('nan')))] for x in oracle.head(4).itertuples()],[112,102,61,113,119])
                    P('The true corruption location is known only for simulations. The oracle refit cannot be used directly on unknown real sources.','CaptionX')
    if (V/'posthoc_smooth_comparison.csv').exists():
        sm=read(V/'posthoc_smooth_comparison.csv')
        if len(sm):
            PAGE();H('Exploratory conventional morphology comparison')
            T(['Source ID','Cohort / trial','Ellis chi²','Smooth chi²','Smooth minus Ellis'],[[x.source_id,f'{x.cohort} / {x.trial}',fmt(x.wide_ellis_chi2),fmt(x.chi2),fmt(x.smooth_minus_ellis)] for x in sm.head(8).itertuples()],[132,152,72,72,79])
            if (O/'Phase11_Smooth_injected_case_1.png').exists():
                F('Phase11_Smooth_injected_case_1.png','Exploratory Gaussian bump/dips and delayed photocentre model. This fit was designed posthoc; a smaller chi² is not a validated new gate.',maxheight=285)
            P('The exploratory morphology fit uses shared timing, a central photometric bump, symmetric dips and a delayed sky-centroid perturbation. This is a conventional numerical alternative, not a proof of the physical origin of a Gaia anomaly.')
    if (O/'Phase11_Radius_Quality_Strata.png').exists():
        PAGE();H('Recovery across physical radius and CCD strata')
        F('Phase11_Radius_Quality_Strata.png','Descriptive Ellis recovery among scored simulations. Each category retains its explicit source and event denominators in the companion tables.',maxheight=300)
        P('The physical radius strata span 10^5–10^6 km and 10^6–10^7 km under illustrative geometry and speed priors. CCD-quality adherence affects evaluation availability. No completeness function for the Galactic population is inferred.')
    if (O/'Phase11_Transfer_Recovery.png').exists():
        PAGE();H('6. Independent-cadence injection transfer')
        F('Phase11_Transfer_Recovery.png','Figure 6. New draws on newly selected stable-labelled Gaia cadences; independent sky transfer is separate from the repeated-cadence calibration.',maxheight=318)
        t=d[(d.cohort=='transfer')&(d.origin=='all')]
        T(['Added signal','Scored / drawn','P8','P9','P10'],[[NAMES.get(x.truth,x.truth),f'{x.N}/{x.planned}',x.predictive_screened,x.conditional_predictive,x.influence_screened] for x in t.itertuples()],[210,105,64,64,64])
        P(f"Status: {s['cohorts']['transfer']['status']}. Fresh stable-labelled sources are not verified physical nulls. These new cadence clusters still represent a selected sample.")
    PAGE();H('7. New Gaia prospective search')
    F('Phase11_Prospective_Search.png','Figure 7. Fixed cohort attrition and ranking tiers. Tier 4 = P10; tier 3 = P9 only; tier 2 = expanded after orbit; tier 1 = original only; tier 0 = no flag.',maxheight=235)
    T(['Field','Group','Requested','Selected','Paired','Scored','Reference','P9','P10'],[[x.field,x.group,x.requested,x.selected,x.both,x.scored,x.wide_after_orbit,x.conditional_predictive,x.influence_screened] for x in rs.itertuples()],[44,99,65,61,57,55,54,36,36])
    P('Targets were selected by fixed random_index order in four 2-degree cones, with catalogue class and quality cuts, without using model scores. Query aborts, missing pairs and failed ingestion are not replacements or negatives.','CaptionX')
    ranked=read(V/'real/flagged_candidates.csv') if (V/'real/flagged_candidates.csv').exists() else pd.DataFrame()
    if len(ranked):
        PAGE();H('8. Ranked observational anomalies')
        T(['Gaia source ID','Tier','Field/group','Wide delta','P9 gain','After ablation'],[[x.source_id,x.tier,f'{x.field}/{x.group}',fmt(x.wide_delta),fmt(x.conditional_null_gap),fmt(x.influence_gain_without_top)] for x in ranked.head(16).itertuples()],[132,36,106,73,80,80])
        P(f'This table lists {min(16,len(ranked))} of {len(ranked)} nonzero-ranked sources. It is a heuristic priority list, not a p-value or probability. All rows and any external query statuses are in the checkpoint. Objects rejected at the higher tiers must not be described as wormhole candidates.')
        detail=read(V/'real/scores.csv');detail=detail[detail.source_id.isin(ranked.source_id)]
        T(['Gaia source ID','Wide advantage','Deletion-refit advantage','Refit improvement','Robust flag'],[[x.source_id,fmt(x.wide_delta),fmt(x.wide_refit_delta),fmt(x.wide_refit_improvement),str(x.wide_robust_flag)] for x in detail.head(16).itertuples()],[142,92,100,95,78])
        P('The wide deletion-refit gate requires point-minus-Ellis chi-squared ≥15 and improvement over null ≥25. This is a separate preceding stage, not the P10 visit screen.','CaptionX')
        if len(ranked):
            fn=V/'real/diagnostic_figures'/f'Phase11_Real_Diagnostic_{ranked.iloc[0].source_id}.png'
            if fn.exists():
                old=B.O;B.O=fn.parent;F(fn.name,'Descriptive replay for the top-ranked flagged real source. No physical model is established by a minimum fit residual alone.',maxheight=205);B.O=old
    if (V/'posthoc_scan_comparison.csv').exists():
        scan=read(V/'posthoc_scan_comparison.csv')
        if len(scan):
            PAGE();H('9. Scan-dependent false flag: exploratory alternative')
            T(['Gaia cadence','Cohort','AL harmonic','Ellis chi²','Scan chi²','Scan − Ellis'],[[x.source_id,x.cohort,x.al_harmonic,fmt(x.wide_ellis_chi2),fmt(x.chi2),fmt(x.scan_minus_ellis)] for x in scan.head(8).itertuples()],[128,85,71,73,69,81])
            fresh=scan[scan.cohort.eq('transfer')];example=fresh.iloc[0] if len(fresh) else scan.iloc[0]
            fn=O/f'Phase11_Scan_Diagnostic_{example.source_id}.png'
            if fn.exists():F(fn.name,'Known synthetic scan perturbation, not an astronomical wormhole candidate. Posthoc in-sample comparison to second- and third-harmonic AL alternatives.',maxheight=282)
            P('The second-harmonic AL family reproduces the toy injection family; the third harmonic is motivated by Gaia calibration documentation, but this is not a DPAC calibration model. Timing and width are searched. This is exploratory in-sample model comparison on selected failures, not a new gate, unbiased recovery estimate or independent validation.')
    PAGE();H('10. Reproducibility and decision')
    H2('Audit status')
    P(f"Status: <b>{ver['status']}</b>. {ver['inherited_files_verified']:,} prior scientific files CRC-verified against the published Phase 10 checkpoint; {ver['frozen_modules_verified']} frozen modules SHA-256 verified; {ver['simulation_events_verified']:,} injected arrays reconstructed; {ver['conditional_sim_evidence']} synthetic and {ver['conditional_real_evidence']} real conditional-prediction evidence sets checked; {ver['acquisition_evidence_files_hashed']:,} acquisition/evidence files hashed.")
    P('This audit reconstructs inputs and checks saved membership, residual and gate arithmetic. It does not independently re-optimize every model fit. All source selection, incomplete cells, parameter draws, score shards and flags are preserved in the released checkpoint.')
    H2('Next experiment')
    P('If any nuisance survives, lock a dedicated conventional model comparison (e.g., correlated smooth photometric-astrometric perturbations and more physical binary/scan models) and test on new independent source cadences. If any real candidate remains, seek independent astrometric, spectroscopic and photometric follow-up. No signal in this sample proves a wormhole. A null result is not a population exclusion.')
    H2('References')
    P('Abe, F. (2010). Gravitational microlensing by the Ellis wormhole, ApJ 725, 787. DOI 10.1088/0004-637X/725/1/787.','CaptionX')
    P('Toki et al. (2011). Astrometric image centroid displacements due to gravitational microlensing by the Ellis wormhole, ApJ 740, 121. DOI 10.1088/0004-637X/740/2/121.','CaptionX')
    P('Holl et al. (2023). Gaia scan-angle-dependent signals and spurious periods, A&amp;A 674, A25. arXiv:2212.11971.','CaptionX')
    P('ESA/Gaia/DPAC (2026). Gaia DR4 documentation: epoch astrometry, binary astrometric models and microlensing. https://gea.esac.esa.int/archive/documentation/GDR4/index.html','CaptionX')
    def footer(c,d):
        c.setStrokeColor(colors.HexColor('#d5dfe4'));c.line(44,42,551,42);c.setFont('DejaVu',8);c.setFillColor(B.INK);c.drawString(44,29,'ELLIS / GAIA DR4  |  PHASE 11 SUPPLEMENT  |  Unreviewed research');c.drawRightString(551,29,str(d.page))
    doc=SimpleDocTemplate(str(O/'Ellis_Wormhole_Phase11_Scientific_Supplement.pdf'),pagesize=A4,rightMargin=44,leftMargin=44,topMargin=40,bottomMargin=53,title='Ellis wormhole Gaia DR4: Phase 11 scientific supplement');doc.build(B.story,onFirstPage=footer,onLaterPages=footer)
if __name__=='__main__':main()
