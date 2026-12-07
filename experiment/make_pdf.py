from pathlib import Path
from bs4 import BeautifulSoup
from reportlab.platypus import SimpleDocTemplate,Paragraph,Spacer,Table,TableStyle,Image,PageBreak,KeepTogether
from reportlab.lib.styles import getSampleStyleSheet,ParagraphStyle
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.lib import colors
from reportlab.lib.enums import TA_LEFT
import html,re,fitz
O=Path('outputs/dee-recovery-reader'); P=Path('outputs/DEE-Recovery-Observability-EN-v0.1.1.pdf')
pdfmetrics.registerFont(TTFont('Arial','/System/Library/Fonts/Supplemental/Arial.ttf'))
pdfmetrics.registerFont(TTFont('ArialBold','/System/Library/Fonts/Supplemental/Arial Bold.ttf'))
pdfmetrics.registerFontFamily('Arial',normal='Arial',bold='ArialBold',italic='Arial',boldItalic='ArialBold')
st=getSampleStyleSheet();st.add(ParagraphStyle(name='BodyA',fontName='Arial',fontSize=9.6,leading=14,spaceAfter=8,textColor=colors.HexColor('#172a21')));st.add(ParagraphStyle(name='TitleA',fontName='ArialBold',fontSize=25,leading=29,textColor=colors.HexColor('#17623e'),spaceAfter=15));st.add(ParagraphStyle(name='H1A',fontName='ArialBold',fontSize=17,leading=21,spaceBefore=15,spaceAfter=10,keepWithNext=True));st.add(ParagraphStyle(name='H2A',fontName='ArialBold',fontSize=11,leading=15,spaceBefore=10,spaceAfter=6,keepWithNext=True));st.add(ParagraphStyle(name='SmallA',fontName='Arial',fontSize=8,leading=11,spaceAfter=7));st.add(ParagraphStyle(name='MathA',fontName='Arial',fontSize=10.4,leading=16,spaceAfter=12,borderPadding=10,backColor=colors.HexColor('#edf5ef')))
def clean(s):return html.escape(s).replace('\u2011','-').replace('\u2013','-').replace('\u2014','-')
def rich(el):
 c=BeautifulSoup(str(el),'html.parser')
 for x in c.find_all(['script','style']):x.decompose()
 for a in c.find_all('a'):
  href=a.get('href','')
  if href.startswith('http'): a.name='link';a.attrs={'href':href,'color':'#17623e'}
  else:a.unwrap()
 for x in c.find_all(['sub','sup','b','strong','i','em','br']):
  if x.name=='strong':x.name='b'
  if x.name=='em':x.name='i'
 for x in c.find_all(True):
  if x.name not in ['sub','sup','b','i','br','link']:x.unwrap()
 return str(c).replace('\u2011','-').replace('\u2013','-').replace('\u2014','-')
soup=BeautifulSoup((O/'en.html').read_text(),'html.parser');story=[]
story+=[Paragraph('Recovery and Observability<br/>in a Reduced DEE Model',st['TitleA']),Paragraph('Held-out perturbations, phase-space recovery and prediction from sparse field sensors',st['H2A']),Paragraph('Aleksey Salkutsan · ORCID 0009-0006-8717-0492<br/>Computational research note v0.1.1 · 7 December 2026',st['BodyA']),Paragraph('Original DEE model and source code: Gerald T. Dahlberg Jr. Lina (AI assistant) contributed implementation, calculations, checks and reader preparation. No endorsement or co-authorship by Gerald is implied.',st['SmallA'])]
story.append(Paragraph('Archive DOI: <link href="https://doi.org/10.5281/zenodo.24945715" color="#17623e">10.5281/zenodo.24945715</link><br/>Source and data: <link href="https://github.com/kernelpanic888/dee-recovery-observability" color="#17623e">github.com/kernelpanic888/dee-recovery-observability</link>',st['SmallA']))
for sec in soup.select('main > section'):
 if sec.get('id')=='explore':continue
 for el in sec.find_all(['h2','h3','p','table','img','div'],recursive=True):
  if el.name=='div' and not any(k in el.get('class',[]) for k in ['formula','note','boundary']):continue
  if el.find_parent(['table','pre']):continue
  if el.name=='h2':story.append(Paragraph(clean(el.get_text(' ',strip=True)),st['H1A']))
  elif el.name=='h3':story.append(Paragraph(rich(el),st['H2A']))
  elif el.name=='p':story.append(Paragraph(rich(el),st['BodyA']))
  elif el.name=='div':story.append(Paragraph(rich(el),st['MathA'] if 'formula' in el.get('class',[]) else st['BodyA']))
  elif el.name=='table':
   rows=[[Paragraph(clean(x.get_text(' ',strip=True)),st['SmallA']) for x in tr.find_all(['td','th'])] for tr in el.find_all('tr')];n=len(rows[0]);w=[475/n]*n
   table=Table(rows,colWidths=w,repeatRows=1,hAlign='LEFT');table.setStyle(TableStyle([('BACKGROUND',(0,0),(-1,0),colors.HexColor('#e4f0e8')),('VALIGN',(0,0),(-1,-1),'TOP'),('LINEBELOW',(0,0),(-1,0),.7,colors.HexColor('#649b79')),('LINEBELOW',(0,1),(-1,-1),.3,colors.HexColor('#d2dfd5')),('LEFTPADDING',(0,0),(-1,-1),6),('RIGHTPADDING',(0,0),(-1,-1),6),('TOPPADDING',(0,0),(-1,-1),6),('BOTTOMPADDING',(0,0),(-1,-1),4)]));story.extend([table,Spacer(1,10)])
  elif el.name=='img' and el.get('src')=='profile-errors.svg':story.extend([Image(str(O/'profile-errors.png'),width=475,height=199),Spacer(1,10)])
 # Avoid rendering protocol JSON in the scientific PDF; protocol is distributed as a separate exact file.
if not story:raise ValueError('empty')
def footer(canvas,doc):
 canvas.saveState();canvas.setFont('Arial',8);canvas.setFillColor(colors.HexColor('#56685d'));canvas.drawString(48,27,'DEE recovery and observability · computational research note v0.1.1');canvas.drawRightString(548,27,str(doc.page));canvas.restoreState()
doc=SimpleDocTemplate(str(P),pagesize=(595.28,841.89),leftMargin=48,rightMargin=48,topMargin=44,bottomMargin=48,title='Recovery and Observability in a Reduced DEE Model',author='Aleksey Salkutsan');doc.build(story,onFirstPage=footer,onLaterPages=footer)
d=fitz.open(P);R=Path('work/dahlberg/pdf-review');R.mkdir(exist_ok=True)
for i,p in enumerate(d):p.get_pixmap(matrix=fitz.Matrix(1,1)).save(R/f'page-{i+1:02}.png')
print('PDF pages',len(d),'text characters',sum(len(p.get_text()) for p in d))
# Contact sheet: every final page is included in visual review.
from PIL import Image as PILImage,ImageOps,ImageDraw
thumbs=[]
for i in range(len(d)):
 im=PILImage.open(R/f'page-{i+1:02}.png').convert('RGB');im.thumbnail((298,421));tile=PILImage.new('RGB',(318,451),'#ddd');tile.paste(im,(10,20));ImageDraw.Draw(tile).text((12,4),str(i+1),fill='black');thumbs.append(tile)
cols=3;rows=(len(thumbs)+cols-1)//cols;sheet=PILImage.new('RGB',(cols*318,rows*451),'#bbb')
for i,im in enumerate(thumbs):sheet.paste(im,((i%cols)*318,(i//cols)*451))
sheet.save(R/'contact.png')
