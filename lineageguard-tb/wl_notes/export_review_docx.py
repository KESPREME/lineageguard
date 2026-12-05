from pathlib import Path
import re
from docx import Document
from docx.shared import Inches, Pt, RGBColor
from docx.oxml import OxmlElement
from docx.oxml.ns import qn
from docx.enum.text import WD_ALIGN_PARAGRAPH

base=Path('/workspace/lineageguard')
source=base/'WeightEditing_Nov2026_Analysis.md'
out=source.with_suffix('.docx')
text=source.read_text()
doc=Document()
sec=doc.sections[0]
sec.top_margin=Inches(.7);sec.bottom_margin=Inches(.65)
sec.left_margin=Inches(.65);sec.right_margin=Inches(.65)
styles=doc.styles
styles['Normal'].font.name='Calibri';styles['Normal'].font.size=Pt(10)
styles['Normal'].paragraph_format.space_after=Pt(5)
for name in ['Title','Heading 1','Heading 2','Heading 3','Heading 4']:
 styles[name].font.name='Calibri'; styles[name].font.color.rgb=RGBColor.from_string('17365D')
 styles[name].paragraph_format.keep_with_next=True
styles['Title'].font.size=Pt(24)
styles['Heading 1'].font.size=Pt(17)
styles['Heading 2'].font.size=Pt(13)
styles['Heading 3'].font.size=Pt(11)

def hyperlink(p,label,url):
 part=p.part
 rel=part.relate_to(url,'http://schemas.openxmlformats.org/officeDocument/2006/relationships/hyperlink',is_external=True)
 h=OxmlElement('w:hyperlink');h.set(qn('r:id'),rel)
 r=OxmlElement('w:r');pr=OxmlElement('w:rPr')
 color=OxmlElement('w:color');color.set(qn('w:val'),'0563C1');pr.append(color)
 ul=OxmlElement('w:u');ul.set(qn('w:val'),'single');pr.append(ul)
 r.append(pr);t=OxmlElement('w:t');t.text=label;r.append(t);h.append(r);p._p.append(h)

def inline(p,s):
 pattern=re.compile(r'(\[[^\]]+\]\(https?://[^)]+\)|\*\*[^*]+\*\*|`[^`]+`)')
 pos=0
 for m in pattern.finditer(s):
  if m.start()>pos:p.add_run(s[pos:m.start()])
  z=m.group()
  if z.startswith('['):
   mm=re.match(r'\[([^\]]+)\]\(([^)]+)\)',z);hyperlink(p,mm.group(1),mm.group(2))
  elif z.startswith('**'):p.add_run(z[2:-2]).bold=True
  else:
   rr=p.add_run(z[1:-1]);rr.font.name='Consolas';rr.font.size=Pt(9)
  pos=m.end()
 if pos<len(s):p.add_run(s[pos:])

def issep(line):return bool(re.fullmatch(r'\s*\|?[\s:|\-]+\|\s*',line))
def cells(line):return [c.strip() for c in line.strip().strip('|').split('|')]
lines=text.splitlines();i=0
while i<len(lines):
 line=lines[i]
 if not line.strip():i+=1;continue
 if line.startswith('|') and i+1<len(lines) and issep(lines[i+1]):
  rows=[cells(line)];i+=2
  while i<len(lines) and lines[i].startswith('|'):
   rows.append(cells(lines[i]));i+=1
  table=doc.add_table(rows=1,cols=len(rows[0]));table.style='Light Shading Accent 1'
  for j,value in enumerate(rows[0]):inline(table.rows[0].cells[j].paragraphs[0],value)
  trpr=table.rows[0]._tr.get_or_add_trPr();repeat=OxmlElement('w:tblHeader');repeat.set(qn('w:val'),'true');trpr.append(repeat)
  for row in rows[1:]:
   cs=table.add_row().cells
   for j,value in enumerate(row):inline(cs[j].paragraphs[0],value)
  for row in table.rows:
   for cell in row.cells:
    for p in cell.paragraphs:
     p.paragraph_format.space_after=Pt(3)
     for r in p.runs:r.font.size=Pt(8.5)
  doc.add_paragraph()
  continue
 heading=re.match(r'^(#{1,5})\s+(.+)',line)
 if heading:
  n=len(heading.group(1));p=doc.add_paragraph(style='Title' if n==1 else 'Heading '+str(n-1));inline(p,heading.group(2));i+=1;continue
 if line.startswith('> '):
  p=doc.add_paragraph(style='Quote');inline(p,line[2:]);i+=1;continue
 if line.startswith('- '):
  p=doc.add_paragraph(style='List Bullet');inline(p,line[2:]);i+=1;continue
 number=re.match(r'^\d+\.\s+(.*)',line)
 if number:
  p=doc.add_paragraph(style='List Number');inline(p,number.group(1));i+=1;continue
 # Markdown hard breaks are kept separate; other adjacent prose joins.
 chunk=[line.rstrip()];hard=line.endswith('  ');i+=1
 while not hard and i<len(lines) and lines[i].strip() and not re.match(r'^(#|\||>|- |\d+\. )',lines[i]):
  chunk.append(lines[i].rstrip());hard=lines[i].endswith('  ');i+=1
 p=doc.add_paragraph();inline(p,' '.join(chunk))

footer=sec.footer.paragraphs[0];footer.alignment=WD_ALIGN_PARAGRAPH.RIGHT
r=footer.add_run('LineageGuard-AMR literature review | ');r.font.size=Pt(8)
field=OxmlElement('w:fldSimple');field.set(qn('w:instr'),'PAGE');footer._p.append(field)
doc.core_properties.title='November 2026 Weight-Editing Research Analysis'
doc.core_properties.subject='WeightLoop, Sparks, DNABERT-2, and LineageGuard-AMR'
doc.core_properties.author='Grok Bot'
doc.core_properties.keywords='literature review; weight editing; validation; LineageGuard-AMR'
doc.save(out)
print(out)
print('DOCX bytes:',out.stat().st_size)
print('Tables:',len(doc.tables),'Paragraphs:',len(doc.paragraphs))
