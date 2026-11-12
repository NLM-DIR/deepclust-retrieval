import argparse,re
from pathlib import Path
from xml.sax.saxutils import escape
import markdown
from bs4 import BeautifulSoup
from reportlab.platypus import SimpleDocTemplate,Paragraph,Spacer,Table,TableStyle,KeepTogether,Preformatted,Image,PageBreak
from reportlab.lib.styles import getSampleStyleSheet,ParagraphStyle
from reportlab.platypus.tableofcontents import TableOfContents
from reportlab.lib import colors
from reportlab.lib.enums import TA_LEFT
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont

a=argparse.ArgumentParser(); a.add_argument('--input',required=True); a.add_argument('--output',required=True); a.add_argument('--font-dir',required=True); args=a.parse_args()
f=Path(args.font_dir)
for name,file in [('DejaVu','DejaVuSans.ttf'),('DejaVuBold','DejaVuSans-Bold.ttf'),('DejaVuItalic','DejaVuSans-Oblique.ttf'),('DejaVuMono','DejaVuSansMono.ttf')]: pdfmetrics.registerFont(TTFont(name,str(f/file)))
pdfmetrics.registerFontFamily('DejaVu',normal='DejaVu',bold='DejaVuBold',italic='DejaVuItalic',boldItalic='DejaVuBold')
styles=getSampleStyleSheet()
for name in ['Normal','BodyText','Title','Heading1','Heading2','Heading3']:
 styles[name].fontName='DejaVu'
styles['BodyText'].fontSize=9; styles['BodyText'].leading=12; styles['BodyText'].spaceAfter=6
styles['BodyText'].allowWidows=0;styles['BodyText'].allowOrphans=0
styles['Title'].fontSize=21; styles['Title'].leading=27
styles['Heading1'].fontSize=14;styles['Heading1'].leading=19;styles['Heading1'].spaceBefore=16
styles['Heading2'].fontSize=11;styles['Heading2'].leading=15
for name in ['Heading1','Heading2','Heading3']:styles[name].keepWithNext=True
styles.add(ParagraphStyle(name='Cell',parent=styles['BodyText'],fontSize=7.5,leading=10,spaceAfter=0))
styles.add(ParagraphStyle(name='CodeBlock',fontName='DejaVuMono',fontSize=8,leading=11,spaceAfter=9))
s=Path(args.input).read_text(); _,meta,s=s.split('---',2)
title=re.search(r'title: "(.*)"',meta)[1]
author=re.search(r'author: "(.*)"',meta)[1]
report_date=re.search(r'date: "(.*)"',meta)[1]
soup=BeautifulSoup(markdown.markdown(s,extensions=['tables','fenced_code']),'html.parser')
def fmt(node):
 if isinstance(node,str): return escape(node)
 inside=''.join(fmt(x) for x in node.children)
 if node.name in ('strong','b'): return '<b>'+inside+'</b>'
 if node.name in ('em','i'): return '<i>'+inside+'</i>'
 if node.name=='code': return '<font name="DejaVuMono">'+inside+'</font>'
 if node.name=='a': return '<a href="'+escape(node.get('href',''),{'"':'&quot;'})+'" color="#1b5685">'+inside+'</a>'
 return inside
class ReportDoc(SimpleDocTemplate):
 def beforeDocument(self):
  self.heading_index=0
 def afterFlowable(self,flowable):
  if isinstance(flowable,Paragraph) and flowable.style.name in ('Heading1','Heading2','Heading3'):
   level=int(flowable.style.name[-1])-1
   key='heading-'+str(self.heading_index);self.heading_index+=1
   text=flowable.getPlainText()
   self.canv.bookmarkPage(key)
   self.canv.addOutlineEntry(text,key,level=level,closed=False)
   if level==0:self.notify('TOCEntry',(0,text,self.page,key))

toc=TableOfContents()
toc.levelStyles=[ParagraphStyle(name='ContentsEntry',parent=styles['BodyText'],fontSize=9.5,leading=15,spaceBefore=4)]
story=[Paragraph(escape(title),styles['Title']),Spacer(1,12),Paragraph(escape(author+' | '+report_date),styles['BodyText']),Spacer(1,14)]
for node in soup.children:
 if not getattr(node,'name',None): continue
 if node.name in ['h1','h2','h3']: story.append(Paragraph(fmt(node),styles['Heading'+node.name[1]]))
 elif node.name=='p':
  embedded=node.find_all('img')
  if embedded:
   for item in embedded:
    source=item.get('src','')
    if '://' in source: raise ValueError('PDF images must be local files: '+source)
    path=(Path(args.input).resolve().parent/source).resolve()
    picture=Image(str(path))
    scale=min(509/picture.imageWidth,600/picture.imageHeight)
    picture.drawWidth=picture.imageWidth*scale
    picture.drawHeight=picture.imageHeight*scale
    story.extend([picture,Spacer(1,8)])
    if item.get('alt'):story.append(Paragraph(escape(item['alt']),styles['Cell']))
  else: story.append(Paragraph(fmt(node),styles['BodyText']))
 elif node.name=='pre': story.append(Preformatted(node.get_text(),styles['CodeBlock'],maxLineLength=95))
 elif node.name in ['ul','ol']:
  for i,li in enumerate(node.find_all('li',recursive=False),1): story.append(Paragraph(('• ' if node.name=='ul' else str(i)+'. ')+fmt(li),styles['BodyText']))
 elif node.name=='div':
  classes=node.get('class',[])
  if 'toc' in classes:story.append(toc)
  elif 'pagebreak' in classes:story.append(PageBreak())
 elif node.name=='table':
  rows=[[Paragraph(fmt(cell),styles['Cell']) for cell in tr.find_all(['th','td'])] for tr in node.find_all('tr')]
  columns=len(rows[0])
  headers=[cell.get_text().strip() for cell in node.find_all('th')]
  if headers[0]=='Missed representative':widths=[245,55,100,109]
  elif headers[0]=='Full-search E-value cutoff':widths=[180,115,90,124]
  elif headers[0]=='Comparison' and 'Direct hits counted' in headers:widths=[190,85,130,104]
  elif columns==4:widths=[80,143,143,143]
  elif headers[0]=='Explanation for direct-only accessions':widths=[155,50,304]
  elif headers[0]=='Cluster representative':widths=[309,100,100]
  elif headers[0]=='Protein accession':widths=[110,260,139]
  elif headers[0]=='Database / source label':widths=[170,180,159]
  elif headers[0]=='Extracted database':widths=[250,90,169]
  elif 'Retrieved / requested proteins' in headers:widths=[80,125,304]
  elif 'Metadata available locally' in headers:widths=[75,210,224]
  else:widths=[509/columns]*columns
  table=Table(rows,colWidths=widths,repeatRows=1,hAlign='LEFT')
  table.setStyle(TableStyle([('BACKGROUND',(0,0),(-1,0),colors.HexColor('#e6edf3')),('VALIGN',(0,0),(-1,-1),'TOP'),('GRID',(0,0),(-1,-1),0.3,colors.HexColor('#c6cdd4')),('LEFTPADDING',(0,0),(-1,-1),6),('RIGHTPADDING',(0,0),(-1,-1),6),('TOPPADDING',(0,0),(-1,-1),6),('BOTTOMPADDING',(0,0),(-1,-1),6)]))
  story.extend([table,Spacer(1,10)])
def footer(canvas,doc):
 canvas.saveState();canvas.setFont('DejaVu',7);canvas.setFillColor(colors.grey);canvas.drawString(43,26,'DeepClust project report | '+report_date);canvas.drawRightString(552,26,str(doc.page));canvas.restoreState()
doc=ReportDoc(args.output,pagesize=(595.28,841.89),leftMargin=43,rightMargin=43,topMargin=42,bottomMargin=43,title=title,author=author)
doc.multiBuild(story,onFirstPage=footer,onLaterPages=footer)
print(args.output)
