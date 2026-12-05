import re,sys
from docx import Document
from docx.shared import Pt, Cm, RGBColor
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.oxml.ns import qn
src,dst=sys.argv[1],sys.argv[2]
doc=Document()
for s in doc.sections: s.left_margin=s.right_margin=Cm(2.2)
st=doc.styles['Normal']; st.font.name='Times New Roman'; st.font.size=Pt(11)
st.element.rPr.rFonts.set(qn('w:eastAsia'),'Times New Roman')
for h in ['Heading 1','Heading 2','Heading 3','Title']:
    doc.styles[h].font.name='Times New Roman'; doc.styles[h].font.color.rgb=RGBColor(0,0,0)
def add_runs(p,text,size=None):
    for part in re.split(r'(\*\*[^*]+\*\*|`[^`]+`|\*[^*\s][^*]*\*)',text):
        if not part: continue
        if part.startswith('**'): r=p.add_run(part[2:-2].replace('`','')); r.bold=True
        elif part.startswith('`'): r=p.add_run(part[1:-1]); r.font.name='Courier New'; r.font.size=Pt(9 if size is None else size-1)
        elif part.startswith('*') and len(part)>2: r=p.add_run(part[1:-1]); r.italic=True
        else: r=p.add_run(part.replace('\\*','*'))
        if size and not part.startswith('`'): r.font.size=Pt(size)
lines=open(src).read().split('\n'); i=0
while i<len(lines):
    l=lines[i]
    if l.lstrip().startswith('|'):
        rows=[]
        while i<len(lines) and lines[i].lstrip().startswith('|'):
            if not re.match(r'^\|[-:| ]+\|$',lines[i].strip()): rows.append([c.strip() for c in lines[i].strip().strip('|').split('|')])
            i+=1
        ncol=len(rows[0]); fs=8 if ncol>=8 else 9
        t=doc.add_table(rows=len(rows),cols=ncol); t.style='Table Grid'
        for r,row in enumerate(rows):
            for c in range(ncol):
                cell=row[c] if c<len(row) else ''
                p=t.cell(r,c).paragraphs[0]; add_runs(p,cell,fs)
                if r==0:
                    for run in p.runs: run.bold=True
        doc.add_paragraph()
        continue
    m=re.match(r'^(#+) (.*)',l)
    if m:
        lv=len(m.group(1)); doc.add_heading(m.group(2),level=0 if lv==1 else min(lv-1,3))
    elif l.startswith('> '):
        p=doc.add_paragraph(); p.paragraph_format.left_indent=Cm(1); add_runs(p,l[2:]); 
        for r in p.runs: r.italic=True
    elif re.match(r'^\s*[-*] ',l):
        lvl=(len(l)-len(l.lstrip()))
        add_runs(doc.add_paragraph(style='List Bullet 2' if lvl>=2 else 'List Bullet'),re.sub(r'^\s*[-*] ','',l))
    elif re.match(r'^\s*\d+\. ',l):
        ind=len(l)-len(l.lstrip())
        p=doc.add_paragraph(); p.paragraph_format.left_indent=Cm(0.9+0.6*(ind>0)); p.paragraph_format.first_line_indent=Cm(-0.6)
        add_runs(p,l.strip())
    elif l.strip(): add_runs(doc.add_paragraph(),l)
    i+=1
doc.save(dst)
