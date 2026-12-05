import re, sys
from docx import Document
from docx.shared import Pt, Cm, RGBColor
from docx.enum.section import WD_ORIENT
from docx.enum.table import WD_TABLE_ALIGNMENT
from docx.oxml.ns import qn
from docx.oxml import OxmlElement

src, dst = sys.argv[1], sys.argv[2]
lines = open(src, encoding='utf-8').read().split('\n')
doc = Document()
sec = doc.sections[0]
sec.orientation = WD_ORIENT.LANDSCAPE
sec.page_width, sec.page_height = Cm(29.7), Cm(21.0)
for m in ('left_margin','right_margin'): setattr(sec, m, Cm(1.6))
sec.top_margin = sec.bottom_margin = Cm(1.5)
st = doc.styles['Normal']; st.font.name = 'Calibri'; st.font.size = Pt(10.5)
st.element.rPr.rFonts.set(qn('w:eastAsia'), 'Calibri')
for h, sz in (('Heading 1', 18), ('Heading 2', 14), ('Heading 3', 12)):
    doc.styles[h].font.size = Pt(sz); doc.styles[h].font.color.rgb = RGBColor(0x1F, 0x3A, 0x5F)

TOK = re.compile(r'(\*\*[^*]+\*\*|`[^`]+`|\*[^*\s][^*]*\*|https?://[^\s|;)]+)')
def add_runs(p, text, size=None, bold=False):
    for part in TOK.split(text):
        if not part: continue
        if part.startswith('**') and part.endswith('**'):
            r = p.add_run(part[2:-2]); r.bold = True
        elif part.startswith('`') and part.endswith('`'):
            r = p.add_run(part[1:-1]); r.font.name = 'Consolas'
        elif part.startswith('*') and part.endswith('*') and len(part) > 2:
            r = p.add_run(part[1:-1]); r.italic = True
        elif part.startswith('http'):
            r = p.add_run(part); r.font.color.rgb = RGBColor(0x1F, 0x4E, 0x9A); r.underline = True
        else:
            r = p.add_run(part)
        if bold: r.bold = True
        if size: r.font.size = Pt(size)

def shade(cell, hexcolor):
    tcPr = cell._tc.get_or_add_tcPr(); s = OxmlElement('w:shd')
    s.set(qn('w:val'), 'clear'); s.set(qn('w:color'), 'auto'); s.set(qn('w:fill'), hexcolor); tcPr.append(s)

def split_row(l):
    l = l.strip()
    if l.startswith('|'): l = l[1:]
    if l.endswith('|'): l = l[:-1]
    return [c.strip() for c in l.split('|')]

i = 0
while i < len(lines):
    l = lines[i]
    if l.startswith('|') and i + 1 < len(lines) and re.match(r'^\|[\s:|-]+\|?\s*$', lines[i+1]):
        hdr = split_row(l); rows = []; i += 2
        while i < len(lines) and lines[i].startswith('|'):
            rows.append(split_row(lines[i])); i += 1
        n = len(hdr); t = doc.add_table(rows=1, cols=n); t.style = 'Table Grid'; t.alignment = WD_TABLE_ALIGNMENT.CENTER
        fs = 9 if n <= 5 else 8
        for j, h in enumerate(hdr):
            c = t.rows[0].cells[j]; c.text = ''; add_runs(c.paragraphs[0], h, fs, bold=True); shade(c, 'D9E2F3')
        for r in rows:
            cells = t.add_row().cells
            for j in range(n):
                cells[j].text = ''; add_runs(cells[j].paragraphs[0], r[j] if j < len(r) else '', fs)
        # repeat header row
        trPr = t.rows[0]._tr.get_or_add_trPr(); th = OxmlElement('w:tblHeader'); th.set(qn('w:val'), 'true'); trPr.append(th)
        doc.add_paragraph()
        continue
    s = l.rstrip()
    if not s.strip(): i += 1; continue
    m = re.match(r'^(#{1,3})\s+(.*)', s)
    if m:
        lvl = len(m.group(1)); p = doc.add_heading('', level=0 if lvl == 1 else lvl - 1 if lvl > 1 else 1)
        if lvl == 1: p = p  # title style
        add_runs(p, m.group(2)); i += 1; continue
    m = re.match(r'^(\s*)[-*]\s+(.*)', s)
    if m:
        depth = len(m.group(1)) // 2
        p = doc.add_paragraph(style='List Bullet' if depth == 0 else 'List Bullet 2'); add_runs(p, m.group(2)); i += 1; continue
    m = re.match(r'^(\s*)(\d+)\.\s+(.*)', s)
    if m:
        p = doc.add_paragraph(); p.paragraph_format.left_indent = Cm(0.6 + 0.6*(len(m.group(1))//2)); p.paragraph_format.first_line_indent = Cm(-0.6)
        p.paragraph_format.space_after = Pt(2); add_runs(p, m.group(2) + '. ' + m.group(3)); i += 1; continue
    if s.startswith('>'):
        if not s.lstrip('> ').strip(): i += 1; continue
        p = doc.add_paragraph(style='Intense Quote'); add_runs(p, s.lstrip('> ').strip()); i += 1; continue
    p = doc.add_paragraph(); add_runs(p, s.strip()); i += 1
doc.save(dst); print('saved', dst)
