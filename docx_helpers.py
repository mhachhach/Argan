"""Shared python-docx helpers for the manuscript, SI and response letter."""
import re
from docx import Document
from docx.shared import Pt, Mm, RGBColor
from docx.enum.text import WD_ALIGN_PARAGRAPH, WD_COLOR_INDEX
from docx.enum.table import WD_TABLE_ALIGNMENT
from docx.oxml.ns import qn
from docx.oxml import OxmlElement

INK = RGBColor(0x0B, 0x0B, 0x0B)
GREY = RGBColor(0x52, 0x51, 0x4E)

def new_doc():
    d = Document()
    s = d.sections[0]
    s.page_width, s.page_height = Mm(210), Mm(297)
    s.left_margin = s.right_margin = Mm(25); s.top_margin = s.bottom_margin = Mm(25)
    st = d.styles['Normal']
    st.font.name = 'Times New Roman'; st.font.size = Pt(11)
    st.element.rPr.rFonts.set(qn('w:eastAsia'), 'Times New Roman')
    st.paragraph_format.space_after = Pt(6); st.paragraph_format.line_spacing = 1.5
    for lvl, size in ((1, 13), (2, 12), (3, 11)):
        h = d.styles[f'Heading {lvl}']
        h.font.name = 'Arial'; h.font.size = Pt(size); h.font.bold = True; h.font.color.rgb = INK
        h.element.rPr.rFonts.set(qn('w:eastAsia'), 'Arial')
        h.paragraph_format.space_before = Pt(12 if lvl == 1 else 8); h.paragraph_format.space_after = Pt(4)
        if lvl == 3:
            h.font.italic = True
    # line numbers (journals ask for them at review)
    sectPr = s._sectPr
    ln = OxmlElement('w:lnNumType'); ln.set(qn('w:countBy'), '1'); ln.set(qn('w:restart'), 'continuous')
    sectPr.append(ln)
    return d

TOKEN = re.compile(r'(⟦.*?⟧|\*\*.*?\*\*|_\{.*?\}|\^\{.*?\}|§.*?§)')

def add_runs(p, text, size=None):
    """Inline markup: **bold**, §italic§, ⟦highlight = author must verify⟧, _{sub}, ^{sup}."""
    for part in TOKEN.split(text):
        if not part:
            continue
        if part.startswith('⟦'):
            r = p.add_run(part[1:-1]); r.font.highlight_color = WD_COLOR_INDEX.YELLOW
        elif part.startswith('**'):
            r = p.add_run(part[2:-2]); r.bold = True
        elif part.startswith('§'):
            r = p.add_run(part[1:-1]); r.italic = True
        elif part.startswith('_{'):
            r = p.add_run(part[2:-1]); r.font.subscript = True
        elif part.startswith('^{'):
            r = p.add_run(part[2:-1]); r.font.superscript = True
        else:
            r = p.add_run(part)
        if size:
            r.font.size = Pt(size)
    return p

def para(d, text, align='justify', size=None, style=None, indent=False, after=None):
    p = d.add_paragraph(style=style)
    add_runs(p, text, size)
    p.alignment = {'justify': WD_ALIGN_PARAGRAPH.JUSTIFY, 'center': WD_ALIGN_PARAGRAPH.CENTER,
                   'left': WD_ALIGN_PARAGRAPH.LEFT}[align]
    if indent:
        p.paragraph_format.first_line_indent = Mm(6)
    if after is not None:
        p.paragraph_format.space_after = Pt(after)
    return p

def bullet(d, text, level=0):
    p = d.add_paragraph(style='List Bullet' if level == 0 else 'List Bullet 2')
    add_runs(p, text)
    p.paragraph_format.line_spacing = 1.3; p.paragraph_format.space_after = Pt(2)
    return p

def numbered(d, text):
    p = d.add_paragraph(style='List Number')
    add_runs(p, text); p.paragraph_format.line_spacing = 1.3; p.paragraph_format.space_after = Pt(2)
    return p

def _shade(cell, hexcol):
    tcPr = cell._tc.get_or_add_tcPr()
    shd = OxmlElement('w:shd'); shd.set(qn('w:val'), 'clear'); shd.set(qn('w:color'), 'auto'); shd.set(qn('w:fill'), hexcol)
    tcPr.append(shd)

def table(d, header, rows, widths_mm, caption=None, note=None, size=8.5):
    if caption:
        cp = d.add_paragraph(); add_runs(cp, caption, 10)
        cp.paragraph_format.keep_with_next = True; cp.paragraph_format.space_before = Pt(8)
        cp.paragraph_format.line_spacing = 1.15
    t = d.add_table(rows=1 + len(rows), cols=len(header))
    t.style = 'Table Grid'; t.alignment = WD_TABLE_ALIGNMENT.CENTER
    t.autofit = False
    for j, (h, w) in enumerate(zip(header, widths_mm)):
        c = t.rows[0].cells[j]; c.width = Mm(w); _shade(c, 'E4E3DE')
        p = c.paragraphs[0]; add_runs(p, f'**{h}**', size); p.paragraph_format.line_spacing = 1.0
        p.paragraph_format.space_after = Pt(0)
    for i, row in enumerate(rows):
        for j, (v, w) in enumerate(zip(row, widths_mm)):
            c = t.rows[i + 1].cells[j]; c.width = Mm(w)
            p = c.paragraphs[0]; add_runs(p, str(v), size); p.paragraph_format.line_spacing = 1.0
            p.paragraph_format.space_after = Pt(0)
    # column widths on grid too
    for j, w in enumerate(widths_mm):
        for cell in t.columns[j].cells:
            cell.width = Mm(w)
    if note:
        np_ = d.add_paragraph(); add_runs(np_, note, 8.5); np_.paragraph_format.line_spacing = 1.15
        np_.paragraph_format.space_after = Pt(10)
    else:
        d.add_paragraph().paragraph_format.space_after = Pt(4)
    return t

def figure(d, path, caption, width_mm=165):
    p = d.add_paragraph(); p.alignment = WD_ALIGN_PARAGRAPH.CENTER
    p.add_run().add_picture(path, width=Mm(width_mm))
    p.paragraph_format.keep_with_next = True
    c = d.add_paragraph(); add_runs(c, caption, 10); c.paragraph_format.line_spacing = 1.15
    c.paragraph_format.space_after = Pt(10)
