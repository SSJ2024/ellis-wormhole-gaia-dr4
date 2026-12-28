"""Render the verified Phase 15R report to a stand-alone PDF; no new analysis."""
import json
from pathlib import Path
import pandas as pd
from reportlab.platypus import SimpleDocTemplate,Paragraph,Spacer,Table,TableStyle,Image,PageBreak
from reportlab.lib.styles import getSampleStyleSheet,ParagraphStyle
from reportlab.lib.enums import TA_LEFT
from reportlab.lib import colors
from reportlab.lib.pagesizes import A4
from xml.sax.saxutils import escape
ROOT=Path(__file__).resolve().parents[1];V=ROOT/'03_validation/phase15'
NAVY=colors.HexColor('#17314c');BLUE=colors.HexColor('#2c689e');GRAY=colors.HexColor('#546371');PALE=colors.HexColor('#edf3f8')
styles=getSampleStyleSheet()
styles.add(ParagraphStyle(name='Deck',fontName='Helvetica',fontSize=12,leading=16,textColor=GRAY,spaceAfter=10))
styles.add(ParagraphStyle(name='SmallNote',fontName='Helvetica',fontSize=9,leading=12,textColor=GRAY,spaceAfter=7))
styles.add(ParagraphStyle(name='Section',fontName='Helvetica-Bold',fontSize=15,leading=19,textColor=NAVY,spaceBefore=9,spaceAfter=7))
styles.add(ParagraphStyle(name='Body',fontName='Helvetica',fontSize=10.5,leading=15,textColor=NAVY,spaceAfter=8))
styles.add(ParagraphStyle(name='DocTitle',fontName='Helvetica-Bold',fontSize=24,leading=29,textColor=NAVY,spaceAfter=9))
styles.add(ParagraphStyle(name='Cell',fontName='Helvetica',fontSize=9.8,leading=12,textColor=NAVY))
styles.add(ParagraphStyle(name='CellHead',fontName='Helvetica-Bold',fontSize=9.8,leading=12,textColor=colors.white))
def par(s,style='Body'):return Paragraph(s,styles[style])
def tbl(rows,widths):
    t=Table([[par(str(v),'CellHead' if i==0 else 'Cell') for v in r] for i,r in enumerate(rows)],colWidths=widths,repeatRows=1,hAlign='LEFT')
    t.setStyle(TableStyle([('BACKGROUND',(0,0),(-1,0),NAVY),('ROWBACKGROUNDS',(0,1),(-1,-1),[colors.white,PALE]),('VALIGN',(0,0),(-1,-1),'TOP'),('TOPPADDING',(0,0),(-1,-1),7),('BOTTOMPADDING',(0,0),(-1,-1),7),('LEFTPADDING',(0,0),(-1,-1),7),('RIGHTPADDING',(0,0),(-1,-1),7),('LINEBELOW',(0,-1),(-1,-1),.5,BLUE)]))
    return t
def footer(c,d):
    c.setStrokeColor(BLUE);c.line(44,46,A4[0]-44,46)
    c.setFillColor(GRAY);c.setFont('Helvetica',8);c.drawString(44,31,'Ellis wormhole detector | Phase 15R | technical validation, not discovery')
    c.drawRightString(A4[0]-44,31,str(d.page))
def main():
    r=json.loads((V/'RESULTS.json').read_text());a,e,n=(r[x] for x in ('all','ellis','negative'));s=pd.read_csv(V/'summary.csv')
    fmt=lambda x:f'{100*x:.2f}%' if x is not None else 'Not available'
    p=V/'Phase15R_Validation_Report.pdf';doc=SimpleDocTemplate(str(p),pagesize=A4,rightMargin=44,leftMargin=44,topMargin=44,bottomMargin=60,title='Ellis wormhole detector: Phase 15R technical validation',author='Ellis wormhole research project')
    story=[par('PHASE 15R  /  TECHNICAL VALIDATION','SmallNote'),par('Ellis wormhole microlensing detector','DocTitle'),par('Independent reconstruction of the joint point-lens and scan-harmonic competitor','Deck'),par(f"<b>Scaling decision: {r['gate']}</b> &nbsp; | &nbsp; {a['scored']:,} of {a['planned']:,} locked trials scored",'Body')]
    story+=[tbl([['Metric','Phase 13b','Phase 15R'],['Ellis recoveries',f"{e['p13b_flags']}/{e['scored']}",f"{e['p15r_flags']}/{e['scored']}"],['Conventional flags',f"{n['p13b_flags']}/{n['scored']}",f"{n['p15r_flags']}/{n['scored']}"],['Sensitivity among scored',fmt(e['p13b_flags']/e['scored']) if e['scored'] else 'Not available',fmt(e['rate'])],['Missing and errors','',f"{a['missing']} missing; {a['error_or_unevaluable']} errors/unevaluable"]],[205,151,151]),Spacer(1,10),Image(str(V/'detector_comparison.png'),width=507,height=225),par('Figure 1. Counts for the completed replacement trials only. Phase 15R cannot promote a trial rejected by Phase 13b.','SmallNote'),par('Scientific interpretation','Section'),par(f"Phase 15R retained {e['p15r_flags']} of {e['p13b_flags']} P13b Ellis recoveries in the scored cohort. The one-sided 95% event-level upper limit for synthetic non-Ellis flags is {fmt(n['upper95_iid'])}, treating events as independent only for descriptive comparison. The corresponding cluster-level upper limit is {fmt(n['cluster_upper95'])}. Neither is a survey-wide false-positive estimate."),par('The original Antigravity files were unavailable. User-reported A: 57/180 Ellis (P15), 59/180 (P13b), 42/180 (P12b), 1/840 false flag; B: 1936/3120 partial with zero reported fakes/errors. These counts are unverified and not pooled.')]
    story += [PageBreak(),par('1. Experimental design','Section'),par('The locked replacement stress cohort comprises 120 variable-background Gaia cadences from the F25-F32 archive (selected F27-F32: 40 classified and 80 unclassified), selected without scores and excluded from previous injection-cadence tables. Fresh catalogue requests failed with HTTP 503 or ABORTED. The analysis is cadence transfer, not independent fresh sky validation.'),tbl([['Suite','Planned','Construction'],['Ellis signal','360','Three radius decades, one draw per source per decade'],['Point lens','360','Paired physical draw'],['Canonical nuisance','960','Eight families per source'],['Compound / extra','1440','Point + scan, eclipse + visit, multivisit + scan or visit, extra multivisit']],[168,63,276]),par('2. Locked model comparison','Section'),par('Use the unchanged Phase 13b screen with foldwise conditional AL prediction. Only baseline flags undergo the new full-sample joint point-lens plus scan-harmonic models (AL harmonics 2 and 3; photometry harmonic 2) and an asymmetric smooth conventional model. A BIC difference of zero or less vetoes the Ellis flag. No new out-of-sample interpretation is made for the BIC veto.'),par('3. Development witness and regression checks','Section'),par('The archived Phase 14 compound false flag (source 6870374826518906240) was rejected by the new joint competitor (BIC difference approximately -108.64). All five new unit tests passed and all three inherited Phase 13b leakage-regression tests passed. These checks are not independent cohort evidence. On 37 previously recovered Phase 14 Ellis injections, the locked veto retained 36 and rejected one; recovery was 36/96 versus 37/96 retrospectively.'),par('4. Integrity audit','Section'),tbl([['Check','Verified count']]+[[k.replace('_',' '),str(v)] for k,v in r['audit'].items()],[335,172])]
    story += [PageBreak(),par('5. Sensitivity and scaling gate','Section'),Image(str(V/'radius_recovery.png'),width=507,height=289.7),par('Figure 2. Recovery stratified by the locked throat-radius decades; denominator is the number scored in each decade.','SmallNote'),tbl([['Prespecified condition','Result']]+[[k.replace('_',' '),'PASS' if v else 'FAIL'] for k,v in r['gates'].items()],[390,117]),par('6. Next step','Section'),par('Recover the original Antigravity multivisit failure and B shards. Investigate losses and false flags only as development evidence; freeze any further change before a new independent validation. Do not scale the real 10,000-source hunt until the fresh stable cohort and source-level false-positive gate are satisfied. No real wormhole has been identified.')]
    fplots=sorted(V.glob('FalseFlag_*.png'))
    if fplots:
        story += [PageBreak(),par('7. Conventional false-flag diagnostic','Section'),Image(str(fplots[0]),width=507,height=338),par('Figure 3. Example conventional synthetic survivor; both fitted predictions are shown at measured epochs. The along-scan values are plotted relative to the same null fit. Lines connect sampled predictions, not continuous measurements.','SmallNote')]
        if (V/'bic_margins.png').is_file():
            story += [Image(str(V/'bic_margins.png'),width=507,height=289.7),par('Figure 4. Best conventional BIC minus Ellis BIC for baseline flags only. Negative values veto; a positive value does not establish a physical wormhole.','SmallNote')]
    doc.build(story,onFirstPage=footer,onLaterPages=footer);print(p)
if __name__=='__main__':main()
