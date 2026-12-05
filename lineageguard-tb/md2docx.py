import re,sys
from docx import Document
from docx.shared import Pt
src,dst=sys.argv[1],sys.argv[2]
doc=Document(); doc.styles['Normal'].font.size=Pt(10)
def add_runs(p,text):
    for part in re.split(r'(\*\*[^*]+\*\*|`[^`]+`|\*[^*]+\*)',text):
        if not part: continue
        if part.startswith('**'): p.add_run(part[2:-2]).bold=True
        elif part.startswith('`'): r=p.add_run(part[1:-1]); r.font.name='Courier New'
        elif part.startswith('*') and len(part)>2: p.add_run(part[1:-1]).italic=True
        else: p.add_run(part)
lines=open(src).read().split('\n'); i=0
while i<len(lines):
    l=lines[i]
    if l.lstrip().startswith('|'):
        rows=[]
        while i<len(lines) and lines[i].lstrip().startswith('|'):
            if not re.match(r'^\|[-| ]+\|$',lines[i].strip()): rows.append([c.strip() for c in lines[i].strip().strip('|').split('|')])
            i+=1
        t=doc.add_table(rows=len(rows),cols=len(rows[0])); t.style='Table Grid'
        for r,row in enumerate(rows):
            for c,cell in enumerate(row[:len(rows[0])]):
                p=t.cell(r,c).paragraphs[0]; add_runs(p,cell)
                if r==0:
                    for run in p.runs: run.bold=True
        continue
    m=re.match(r'^(#+) (.*)',l)
    if m: doc.add_heading(m.group(2),level=min(len(m.group(1)),4))
    elif re.match(r'^\s*[-*] ',l):
        lvl=(len(l)-len(l.lstrip()))//2
        add_runs(doc.add_paragraph(style='List Bullet 2' if lvl else 'List Bullet'),re.sub(r'^\s*[-*] ','',l))
    elif re.match(r'^\s*\d+\. ',l):
        add_runs(doc.add_paragraph(style='List Number'),re.sub(r'^\s*\d+\. ','',l))
    elif l.strip(): add_runs(doc.add_paragraph(),l)
    i+=1
doc.save(dst)
