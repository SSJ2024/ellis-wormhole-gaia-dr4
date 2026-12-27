"""Build the Phase 10 supplementary scientific report from verified score tables."""
from pathlib import Path
import json,html
import pandas as pd
from PIL import Image as PILImage
from reportlab.platypus import SimpleDocTemplate,Paragraph,Spacer,Table,TableStyle,Image,PageBreak
from reportlab.lib import colors
from reportlab.lib.styles import getSampleStyleSheet,ParagraphStyle
from reportlab.lib.pagesizes import A4
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfbase import pdfmetrics
ROOT=Path(__file__).resolve().parents[1];V=ROOT/'03_validation/phase10';O=ROOT/'04_results'
BLUE=colors.HexColor('#173c58');TEAL=colors.HexColor('#157e6d');INK=colors.HexColor('#1f2937');FILL=colors.HexColor('#edf3f5')
for k,f in [('DejaVu','DejaVuSans.ttf'),('DejaVuBold','DejaVuSans-Bold.ttf')]:pdfmetrics.registerFont(TTFont(k,'/usr/share/fonts/truetype/dejavu/'+f))
pdfmetrics.registerFontFamily('DejaVu',normal='DejaVu',bold='DejaVuBold',italic='DejaVu',boldItalic='DejaVuBold')
styles=getSampleStyleSheet()
for name,font,fs,ld,color in [('Title','DejaVuBold',24,29,BLUE),('Heading1','DejaVuBold',16,21,BLUE),('Heading2','DejaVuBold',11,15,TEAL),('BodyText','DejaVu',9,14,INK)]:
    styles[name].fontName=font;styles[name].fontSize=fs;styles[name].leading=ld;styles[name].textColor=color;styles[name].spaceAfter=8
styles.add(ParagraphStyle('Cell',fontName='DejaVu',fontSize=7.4,leading=10,textColor=INK))
styles.add(ParagraphStyle('Head',fontName='DejaVuBold',fontSize=7.4,leading=10,textColor=colors.white))
styles.add(ParagraphStyle('CaptionX',fontName='DejaVu',fontSize=8,leading=11,textColor=colors.HexColor('#4b5563'),spaceAfter=9))
story=[]
def p(t,style='BodyText'):story.append(Paragraph(t,styles[style]))
def h(t):p(t,'Heading1')
def h2(t):p(t,'Heading2')
def table(headers,rows,widths):
    data=[[Paragraph(html.escape(str(s)),styles['Head']) for s in headers]]+[[Paragraph(html.escape(str(s)),styles['Cell']) for s in row] for row in rows]
    t=Table(data,colWidths=widths,repeatRows=1,hAlign='LEFT')
    t.setStyle(TableStyle([('BACKGROUND',(0,0),(-1,0),BLUE),('ROWBACKGROUNDS',(0,1),(-1,-1),[colors.white,FILL]),('VALIGN',(0,0),(-1,-1),'TOP'),('TOPPADDING',(0,0),(-1,-1),5),('BOTTOMPADDING',(0,0),(-1,-1),5),('LINEBELOW',(0,-1),(-1,-1),.5,colors.HexColor('#b7c6cf'))]))
    story.extend([t,Spacer(1,9)])
def fig(name,cap,maxheight=340):
    path=O/name;im=PILImage.open(path);w,h=im.size;outw=min(507,maxheight*w/h);out=Image(str(path),width=outw,height=outw*h/w);out.hAlign='CENTER';story.append(out);p(cap,'CaptionX')
def page():story.append(PageBreak())
def read(name):return pd.read_csv(V/name,dtype={'source_id':str})
def cohort(c):return 'Fresh independent' if c=='fresh' else 'Archival transfer'
def main():
    r=read('truth_recovery.csv');q=read('real_control_summary.csv');a=read('influence_attrition.csv');b=read('paired_cluster_bootstrap.csv');v=json.loads((V/'verification.json').read_text())
    p('ELLIS WORMHOLE / GAIA DR4','Heading2');p('Phase 10: Predictive visit-influence validation','Title')
    p('Scientific supplementary report · Track A · 27 December 2026','CaptionX')
    p('A prospective, locked detector-validation pilot. The underlying working manuscript covers phases 1–9; the present supplement reports the next independent test.')
    h2('Executive results')
    rows=[]
    for c,g in r.groupby('cohort',sort=False):
        e=g[g.truth=='ellis'].iloc[0];f=g[g.truth!='ellis'].sum(numeric_only=True)
        rows.append([cohort(c),int(g.N.sum()),f"{int(e.predictive_screened)}/{int(e.N)}",f"{int(e.conditional_predictive)}/{int(e.N)}",f"{int(e.influence_screened)}/{int(e.N)}",f"{int(f.conditional_predictive)} → {int(f.influence_screened)} / {int(f.N)}"])
    table(['Cohort','Simulations','P8 Ellis','P9 Ellis','P10 Ellis','Non-Ellis P9→P10'],rows,[118,64,73,73,73,106])
    p(f"Fresh real Gaia controls: {int(q.selected.sum())}/78 selected, {int(q.both.sum())} paired products, {int(q.ingested.sum())} ingested, {int(q.N.sum())} scored. Reference flags: {int(q.Reference.sum())}; P9 predictive: {int(q['P9 predictive'].sum())}; P10 influence: {int(q['P10 influence'].sum())}.")
    h2('Locked rule')
    p('For Phase 9 conditional flags only: identify the observing visit with greatest signed cross-fitted along-scan (AL) squared-pull improvement, null minus Ellis. Without refitting predictions, the remaining gain must be ≥9. Refit the same models after removing the entire nominated visit from both G photometry and AL astrometry: retain ≥25 matched observations, rank 5, point-minus-Ellis Δχ² ≥15 and null-minus-Ellis Δχ² ≥25. Both tests must pass; unevaluable cases are not passes. No thresholds changed after the freeze.')
    h2('Interpretation')
    p('A screen measures consistency with a model against a specified test distribution; it does not prove unusual spacetime geometry. Simulations retain Gaia observing noise, times, scan angles and measured CCD masks, but the Gaia processing system is not rerun. The archival and fresh cohorts are not pooled for claims of independent validation. No survey completeness, abundance, or discovery probability is inferred.')
    p('Protocol SHA-256: '+v['protocol_sha256'],'CaptionX')
    if (O/'Phase10_Nuisance_Case_Study.png').exists():
        h2('Illustrative independent nuisance rejection')
        fig('Phase10_Nuisance_Case_Study.png','Figure S1. A simulated multi-visit confound on an archival cadence fell narrowly below the locked arithmetic threshold (18.18 to 8.69 vs 9), despite passing the deletion refit. This is a borderline rejection, not proof of universal specificity.',maxheight=151)
    page();h('1. Recovery and nuisance challenge')
    fig('Phase10_Recovery_and_Nuisance.png','Figure S2. Fraction of scored events reaching each frozen tier. P10 is nested within P9 predictive. Cohorts have distinct source cadences and new deterministic draws.',maxheight=340)
    rows=[]
    for c,g in r.groupby('cohort',sort=False):
        for z in g.itertuples():
            rows.append([cohort(c),z.truth.replace('_',' '),z.N,z.wide_after_orbit,z.predictive_screened,z.conditional_predictive,z.influence_screened])
    table(['Cohort','Injected truth','N','Ref.','P8 pred.','P9 pred.','P10'],rows,[104,143,40,49,57,57,57])
    page();h('2. Visit-influence diagnostics')
    fig('Phase10_Influence_Margins.png','Figure S3. The left panel tests arithmetic ablation; the right panel tests the independent refit on the remaining visits. Axes are symmetrically logarithmic to show small and large values.',maxheight=240)
    table(['Cohort','Truth','P9 flags','Ablation pass','Refit pass','Uneval.','Both pass'],[[cohort(x.cohort),x.truth,x.conditional_flags,x.ablation_pass,x.refit_pass,x.unevaluable,x.both_pass] for x in a.itertuples()],[116,69,58,69,69,62,64])
    h2('Source-cluster paired differences')
    t=b[b.contrast=='P10 − P9'];table(['Cohort','Truth','Change (pp)','95% interval (pp)','Cadences'],[[cohort(x.cohort),x.truth,f'{100*x.rate_difference:+.2f}',f'{100*x.cluster_lo:+.2f} to {100*x.cluster_hi:+.2f}',x.source_clusters] for x in t.itertuples()],[123,84,89,131,80])
    p('10,000 paired source-cluster bootstrap resamples. The uncertainty is conditional on these cadences and simulation distributions; zero observed flags or a zero-width empirical bootstrap interval cannot establish zero population false-alarm risk.')
    if (O/'Phase10_Fresh_Nuisance_Case_Study.png').exists():
        page();h('3. Fresh nuisance rejection and sensitivity cost')
        fig('Phase10_Fresh_Nuisance_Case_Study.png','Figure S4. A new multi-visit confound on the previously untested Gaia cadence 2969217308132908928 falls from 24.39 to 4.73 when the selected visit is subtracted, below threshold 9; the deletion refit passes.',maxheight=245)
        flags=read('conditional_flags.csv');bad=flags[~flags.influence_screened]
        table(['Cohort / truth','Cadence / trial','Total gain','After ablation','Refit Δχ²'],[[cohort(x.cohort)+' / '+x.truth.replace('_',' '),str(x.source_id)+' / '+str(x.trial),f'{x.conditional_null_gap:.2f}',f'{x.influence_gain_without_top:.2f}',f'{x.influence_refit_delta:.2f}'] for x in bad.itertuples()],[115,150,76,86,80])
        p('Both newly rejected nuisance cases and all three rejected Ellis cases passed the deletion refit but failed the arithmetic gain threshold. The stricter gate therefore reduces sensitivity as well as rejecting some confounds. The two rejected nuisance examples are useful but too few to estimate a survey false-alarm rate.')
        p('Keep Phase 9 as the more sensitive candidate ranking and Phase 10 as a stricter supplementary label until tested on a larger and representative validation sample.')
    page();h('4. Prospective independent Gaia controls')
    fig('Phase10_Prospective_Controls.png','Figure S5. Acquisition attrition and scored flags by locked cell. Missing observations do not count as negatives.',maxheight=250)
    table(['Field','Group','Selected','Paired','Scored','Ref.','P9','P10'],[[x.field,x.group.replace('_',' '),x.selected,x.both,x.N,x.Reference,q.loc[i,'P9 predictive'],q.loc[i,'P10 influence']] for i,x in enumerate(q.itertuples())],[40,143,63,52,52,51,51,55])
    p('Two fixed 2-degree cones, F7 (80°, −20°) and F8 (285°, +25°). New stars selected by ranked random_index, G 15–19, epoch-product flags. Stable standard RUWE &lt;1.4 and ≥45 catalogue transits; quality challenge 1.4≤RUWE&lt;2 and ≥30. Classified control labels are not perfect physical ground truth. Complete paired measurements must also satisfy the minimum usable-transit rule.')
    p('The prior original control plan remains 178 selected and 169 scored through Phase 9, of 360 planned. Phase 10 adds a separate prospective sample under the new protocol. No replacements were made for unavailable targets.')
    z=read('real/scores.csv');g=z[z.old_final_flag]
    if len(g):
        page();h('5. Original-only observational flag')
        for x in g.itertuples():
            h2('Gaia '+x.source_id)
            p(f'Original point-minus-Ellis Δχ² {x.old_delta:.2f}; expanded Δχ² {x.wide_delta:.2f}, below the required 15. Expanded Ellis χ² {x.wide_ellis_chi2:.2f}; periodic orbital-motion competitor χ² {x.orbit_chi2:.2f}. No surviving expanded or predictive flag.')
            fn='Phase10_Real_Diagnostic_'+x.source_id+'.png'
            if (O/fn).exists():fig(fn,'Figure S6. Observed G flux and along-scan positions after subtraction of the astrometric null, compared with the expanded point and Ellis lenses and the periodic orbital-motion competitor. These are reconstructed or replayed model predictions; this diagnostic was not an additional selection gate.',maxheight=310)
            table(['Model','Joint χ²','Interpretation'],[['Original Ellis',f'{x.old_ellis_chi2:.2f}','Original detector flag'],['Expanded point',f'{x.wide_point_chi2:.2f}','Alternative ordinary lens'],['Expanded Ellis',f'{x.wide_ellis_chi2:.2f}','Δχ² below threshold; θE at upper bound'],['Periodic orbital motion',f'{x.orbit_chi2:.2f}','Better raw χ²; physical identity unconfirmed']],[126,92,289])
            p('The source was a stable-labelled challenge control (RUWE 1.619), not a targeted wormhole candidate. The near-flat flux and similar astrometric models do not identify exotic lens geometry. The periodic model is a comparison to a conventional hypothesis, not a confirmed orbit or binary diagnosis. No independent counterpart or source-specific follow-up was performed.')
    page();h('6. Quality transfer and reproducibility')
    fig('Phase10_Quality_Transfer.png','Figure S7. CCD quality variation and descriptive Ellis recovery by cohort and quality stratum. Sources and events are clustered, not independent trials.',maxheight=235)
    h2('Reproducibility audit')
    p(f"{v['frozen_code_files']} inherited modules byte-checked against Week 9; {v['simulation_events_verified']} simulation cases reconstructed, {v['injection_files_hashed']} injection files hashed, {v['verified_raw_products']} split products verified, {v['simulation_conditional_evidence_verified']} synthetic conditional-prediction evidence sets checked. Audit reconciles signals, uncertainties, CCD masks, visit/fold assignments, χ² and gate decisions; it does not independently re-optimize every fit.")
    h2('Next scientific decision')
    p('Keep preceding tiers and P10 as a supplementary rank. Independently test a larger, representative injection and control set, including compact-object microlensing, correlated calibration errors, variable blends and binary motion. Estimate population sensitivity and trial-corrected false-alarm rates before launching a survey-scale search. Any surviving real anomaly requires source-specific conventional-model comparison and independent observations.')
    p('Data: ESA/Gaia/DPAC, Gaia DR4 epoch astrometry and photometry, via ESA Gaia Archive/DataLink (https://gea.esac.esa.int/archive/). The complete scientific report, protocol, code, figures, CSV tables and acquisition manifests accompany this supplement. No astrophysical wormhole detection is asserted.','CaptionX')
    def footer(c,d):
        c.setStrokeColor(colors.HexColor('#d5dfe4'));c.line(44,42,551,42);c.setFont('DejaVu',8);c.setFillColor(INK);c.drawString(44,29,'ELLIS / GAIA DR4  •  PHASE 10 SUPPLEMENT  |  Unreviewed research');c.drawRightString(551,29,str(d.page))
    doc=SimpleDocTemplate(str(O/'Ellis_Wormhole_Phase10_Scientific_Supplement.pdf'),pagesize=A4,rightMargin=44,leftMargin=44,topMargin=40,bottomMargin=53,title='Ellis wormhole Gaia DR4: Phase 10 scientific supplement')
    doc.build(story,onFirstPage=footer,onLaterPages=footer)
if __name__=='__main__':main()
