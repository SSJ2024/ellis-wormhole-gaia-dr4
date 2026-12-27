"""Build the scientific working manuscript from the editable Markdown and archived figures."""
from pathlib import Path
from xml.sax.saxutils import escape
from reportlab.lib import colors
from reportlab.lib.enums import TA_LEFT, TA_CENTER
from reportlab.lib.pagesizes import A4
from reportlab.lib.styles import ParagraphStyle
from reportlab.lib.units import inch
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.platypus import BaseDocTemplate, Frame, PageTemplate, Paragraph, Spacer, Image, Table, TableStyle, KeepTogether, HRFlowable
import re
from PIL import Image as PILImage
HERE=Path(__file__).resolve().parent
OUT=HERE/"Ellis_Wormhole_Gaia_DR4_Scientific_Manuscript.pdf"
FONT=Path("/usr/share/fonts/truetype/dejavu")
for name,file in [("Serif","DejaVuSerif.ttf"),("SerifBold","DejaVuSerif-Bold.ttf"),("SerifItalic","DejaVuSerif-Italic.ttf"),("Sans","DejaVuSans.ttf"),("SansBold","DejaVuSans-Bold.ttf"),("SansItalic","DejaVuSans-Oblique.ttf")]:
    pdfmetrics.registerFont(TTFont(name,str(FONT/file)))
pdfmetrics.registerFontFamily("Serif",normal="Serif",bold="SerifBold",italic="SerifItalic",boldItalic="SerifBold")
pdfmetrics.registerFontFamily("Sans",normal="Sans",bold="SansBold",italic="SansItalic",boldItalic="SansBold")
NAVY=colors.HexColor("#18374E"); BLUE=colors.HexColor("#21667D"); GRAY=colors.HexColor("#51616B"); DARK=colors.HexColor("#182831"); PALE=colors.HexColor("#E9F0F2"); RULE=colors.HexColor("#C2D2D7")
W,H=A4; M=45; CW=W-2*M
def ps(name,**kwargs):
    d=dict(fontName="Serif",fontSize=9.6,leading=14.0,textColor=DARK,spaceAfter=7,splitLongWords=True,allowWidows=0,allowOrphans=0)
    d.update(kwargs)
    return ParagraphStyle(name,**d)
style={
 "title":ps("title",fontName="SerifBold",fontSize=25,leading=30,textColor=NAVY,spaceBefore=14,spaceAfter=12),
 "subtitle":ps("subtitle",fontName="Sans",fontSize=12.3,leading=18,textColor=BLUE,spaceAfter=8),
 "byline":ps("byline",fontName="Sans",fontSize=9.4,leading=14,textColor=GRAY,spaceAfter=8),
 "status":ps("status",fontName="Sans",fontSize=8.4,leading=12.7,textColor=GRAY,spaceAfter=12,backColor=PALE,borderPadding=9),
 "h2":ps("h2",fontName="SansBold",fontSize=15,leading=19,textColor=NAVY,spaceBefore=14,spaceAfter=8,keepWithNext=True),
 "h3":ps("h3",fontName="SansBold",fontSize=11.4,leading=15.5,textColor=BLUE,spaceBefore=10,spaceAfter=5,keepWithNext=True),
 "body":ps("body"),
 "keywords":ps("keywords",fontName="Sans",fontSize=8.5,leading=12.3,textColor=GRAY,spaceBefore=3,spaceAfter=9),
 "equation":ps("equation",fontName="Serif",fontSize=10.1,leading=16,textColor=NAVY,alignment=TA_CENTER,spaceBefore=3,spaceAfter=10,backColor=PALE,borderPadding=7),
 "caption":ps("caption",fontName="Sans",fontSize=8.5,leading=12.3,textColor=GRAY,spaceBefore=4,spaceAfter=9),
 "table":ps("table",fontName="Sans",fontSize=8.0,leading=11.5,spaceAfter=0,textColor=DARK),
 "thead":ps("thead",fontName="SansBold",fontSize=8.0,leading=11.5,spaceAfter=0,textColor=colors.white),
 "bullet":ps("bullet",leftIndent=14,firstLineIndent=-11,spaceAfter=5),
 "ref":ps("reference",fontSize=8.8,leading=12.6,leftIndent=15,firstLineIndent=-15,spaceAfter=4),
}
def fmt(s):
    # Escape first. Markdown code and bold; clickable public reference URLs.
    s=escape(s)
    s=re.sub(r"\*\*(.+?)\*\*",r"<b>\1</b>",s)
    s=re.sub(r"`([^`]+)`",r'<font name="Sans">\1</font>',s)
    s=re.sub(r'(https?://[^\s&,;\)]+(?:&amp;[^\s,;\)]+)?)',lambda m: '<link color="#21667D" href="'+m.group(1).rstrip(".")+'">'+m.group(1).rstrip(".")+"</link>"+("." if m.group(1).endswith(".") else ""),s)
    return s
def p(s,st="body"): return Paragraph(fmt(s),style[st])
def table_from(lines,cap):
    rows=[[c.strip() for c in ln.strip().strip("|").split("|")] for ln in lines]
    rows=[rows[0]]+rows[2:]
    n=len(rows[0]); assert all(len(r)==n for r in rows), rows
    # Proportions determined by the particular table content, retaining wider text columns.
    if n==3: weights=[.23,.38,.39] if "Phase" in rows[0][0] else [.20,.40,.40]
    elif n==4: weights=[.28,.24,.24,.24]
    elif n==5: weights=[.27,.17,.15,.15,.26] if "Source" in rows[0][0] else [.30,.175,.175,.175,.175]
    elif n==7: weights=[.22,.10,.13,.13,.13,.13,.16]
    elif n==8: weights=[.245]+[.755/7]*7
    else: weights=[1/n]*n
    widths=[CW*w/sum(weights) for w in weights]
    rendered=[[p(cell,"thead" if i==0 else "table") for cell in row] for i,row in enumerate(rows)]
    t=Table(rendered,colWidths=widths,repeatRows=1,hAlign="LEFT")
    t.setStyle(TableStyle([("BACKGROUND",(0,0),(-1,0),NAVY),("VALIGN",(0,0),(-1,-1),"TOP"),("LEFTPADDING",(0,0),(-1,-1),4.5),("RIGHTPADDING",(0,0),(-1,-1),4.5),("TOPPADDING",(0,0),(-1,-1),3.8),("BOTTOMPADDING",(0,0),(-1,-1),3.8),("ROWBACKGROUNDS",(0,1),(-1,-1),[colors.white,PALE]),("LINEBELOW",(0,-1),(-1,-1),.6,RULE)]))
    return KeepTogether([Spacer(1,4),t,p(cap,"caption") if cap else Spacer(1,7)])
def figure(path,cap):
    im=HERE/path
    assert im.is_file(), im
    iw,ih=PILImage.open(im).size
    size=min(CW/iw,340/ih)
    # Benchmark's taller layout is allowed more vertical space for readable subpanels.
    if "Izanamisia_Benchmark" in path: size=min(CW/iw,405/ih)
    image=Image(str(im),width=iw*size,height=ih*size,hAlign="CENTER")
    return KeepTogether([Spacer(1,6),image,p(cap,"caption")])
lines=(HERE/"manuscript.md").read_text().splitlines()
story=[];i=0
while i<len(lines):
    ln=lines[i].strip()
    if not ln: i+=1;continue
    if ln.startswith("# "):
        story.append(p(ln[2:],"title"));i+=1;continue
    if ln.startswith("## "): story.append(p(ln[3:],"h2"));i+=1;continue
    if ln.startswith("### "): story.append(p(ln[4:],"h3"));i+=1;continue
    if ln.startswith("@") and not ln.startswith("@tablecaption "):
        tag,s=ln[1:].split(" ",1)
        story.append(p(s,tag));i+=1;continue
    if ln.startswith("|"):
        entries=[]
        while i<len(lines) and lines[i].strip().startswith("|"):
            entries.append(lines[i]); i+=1
        j=i
        while j<len(lines) and not lines[j].strip(): j+=1
        cap=None
        if j<len(lines) and lines[j].startswith("@tablecaption "):
            cap=lines[j][14:];i=j+1
        story.append(table_from(entries,cap));continue
    if ln.startswith("!["):
        m=re.match(r'!\[(.+)\]\((.+)\)$',ln); assert m,ln
        story.append(figure(m.group(2),m.group(1)));i+=1;continue
    if ln.startswith("- ") or re.match(r'^\d+\. ',ln):
        story.append(p(("• "+ln[2:]) if ln.startswith("- ") else ln,"bullet"));i+=1;continue
    if re.match(r'^\[\d+\] ',ln):
        story.append(p(ln,"ref"));i+=1;continue
    # each non-empty line is a manuscript paragraph.
    story.append(p(ln));i+=1
def draw_page(c,doc):
    c.setFillColor(NAVY);c.rect(0,H-5,W,5,stroke=0,fill=1)
    c.setFont("SansBold",7.5);c.setFillColor(GRAY)
    c.drawString(M,H-24,"ELLIS WORMHOLE PROJECT  |  GAIA DR4")
    c.setFont("Sans",7.5);c.drawRightString(W-M,H-24,"WORKING MANUSCRIPT  •  DEC 2026")
    c.setStrokeColor(RULE);c.setLineWidth(.6);c.line(M,H-33,W-M,H-33)
    c.line(M,36,W-M,36)
    c.setFont("Sans",7);c.setFillColor(GRAY);c.drawString(M,23,"Preliminary research • No wormhole detection or population constraint")
    c.drawRightString(W-M,23,f"{doc.page:02d}")
doc=BaseDocTemplate(str(OUT),pagesize=A4,leftMargin=M,rightMargin=M,topMargin=44,bottomMargin=45,title="Testing the weak-field Ellis wormhole lens with Gaia DR4 epoch photometry and astrometry",author="Ellis Wormhole Project",subject="Preliminary scientific working manuscript; Phases 1–9 and proposed Phases 10–14")
frame=Frame(M,45,CW,H-89,id="main",leftPadding=0,rightPadding=0,topPadding=0,bottomPadding=0)
doc.addPageTemplates([PageTemplate(id="main",frames=[frame],onPage=draw_page)])
doc.build(story)
print(OUT,OUT.stat().st_size)
