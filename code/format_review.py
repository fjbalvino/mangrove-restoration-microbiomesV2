"""Apply a plain author-review layout without altering scientific content.

ISME requirements are distinguished from working-layout choices in
docs/MANUSCRIPT_FORMAT.md. Figures remain beside the relevant results.
"""
import re
from docx.shared import Inches, Pt, RGBColor
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.oxml.ns import qn


def format_review(doc, kind):
    if kind not in ('main', 'supplement'):
        raise ValueError('Expected main or supplement')
    # Capture identities before moving or clearing paragraph formatting.
    headings = {p.text: p.style.name for p in doc.paragraphs
                if p.style.name in ('Title', 'Heading 1', 'Heading 2', 'Heading 3')}
    anchors = ({
        '1': 'A retained reference repertoire coexists',
        '2': 'Environmental associations involve carbon',
        '3': 'Vertical functional redistribution coexists',
        '4': 'Reference proximity follows local',
        '5': 'Discussion',
    } if kind == 'main' else {
        'S1': 'Supplementary Table S4.',
        'S2': 'Supplementary Table S6.',
        'S3': 'Supplementary Table S6.',
    })
    paragraphs = list(doc.paragraphs)
    for i, picture in enumerate(paragraphs):
        drawings = picture._p.xpath('.//wp:inline')
        if not drawings:
            continue
        cap = paragraphs[i + 1]
        match = re.match(r'(?:Supplementary )?Figure (S?\d+)\.', cap.text)
        if not match:
            raise ValueError('Image lacks an immediately following numbered caption')
        target = next(p for p in doc.paragraphs
                      if p.text.startswith(anchors[match[1]]))
        alt = drawings[0].find(qn('wp:docPr')).get('descr')
        if not alt:
            raise ValueError('Image lacks a verified alternative description')
        alt_p = doc.add_paragraph('Alt text: ' + alt)
        for p in (picture, cap, alt_p):
            target._p.addprevious(p._p)
    # Remove layout-only paragraphs left by the old end-of-document displays.
    for p in list(doc.paragraphs):
        for br in p._p.xpath('.//w:br[@w:type="page"]'):
            br.getparent().remove(br)
        if not p.text.strip() and not p._p.xpath('.//w:drawing'):
            p._p.getparent().remove(p._p)
    for section in doc.sections:
        section.top_margin = section.bottom_margin = Inches(1)
        section.left_margin = section.right_margin = Inches(1)
        for p in section.header.paragraphs:
            p.clear()
    for name in ('Normal', 'Title', 'Subtitle', 'Heading 1', 'Heading 2', 'Heading 3', 'Caption'):
        style = doc.styles[name]
        style.font.name = 'Times New Roman'
        style.font.size = Pt(12)
        style.font.color.rgb = RGBColor(0, 0, 0)
        style.font.bold = name in ('Title', 'Heading 1', 'Heading 2', 'Heading 3')
    for p in doc.paragraphs:
        text = p.text
        pf = p.paragraph_format
        pf.line_spacing = 2
        pf.space_before = Pt(0)
        pf.space_after = Pt(6)
        pf.keep_with_next = False
        pf.keep_together = False
        pf.widow_control = True
        pf.page_break_before = False
        p.alignment = WD_ALIGN_PARAGRAPH.LEFT
        label = re.match(r'((?:Supplementary )?(?:Figure|Table) S?\d+\.)(.*)', text, re.S)
        if label:
            p.clear()
            p.add_run(label[1])
            p.add_run(label[2])
        for run in p.runs:
            run.font.name = 'Times New Roman'
            run.font.size = Pt(12)
            run.font.color.rgb = RGBColor(0, 0, 0)
            run.bold = False
        if text in headings:
            p.style = doc.styles[headings[text]]
            pf.line_spacing = 1.15
            pf.space_before = Pt(12)
            pf.keep_with_next = True
            for run in p.runs:
                run.bold = True
        if label:
            p.runs[0].bold = True
            is_table = bool(re.match(r'(?:Supplementary )?Table ', text))
            pf.page_break_before = is_table
            pf.keep_with_next = True
            pf.line_spacing = 1.15 if is_table else 1
            if not is_table:
                for run in p.runs:
                    run.font.size = Pt(11)
        if text.startswith('Alt text:'):
            pf.line_spacing = 1
            for run in p.runs:
                run.font.size = Pt(11)
        if p._p.xpath('.//w:drawing'):
            p.alignment = WD_ALIGN_PARAGRAPH.CENTER
            pf.line_spacing = 1
            pf.space_before = Pt(6)
            pf.keep_with_next = True
            pf.page_break_before = True
    for shape in doc.inline_shapes:
        ratio = shape.height / shape.width
        shape.width = Pt(451.2)
        shape.height = int(shape.width * ratio)
    for table in doc.tables:
        for row in table.rows:
            for cell in row.cells:
                for shade in cell._tc.xpath('./w:tcPr/w:shd'):
                    shade.getparent().remove(shade)
                for p in cell.paragraphs:
                    p.paragraph_format.line_spacing = 1
                    p.paragraph_format.space_before = Pt(1)
                    p.paragraph_format.space_after = Pt(1)
                    for run in p.runs:
                        run.font.name = 'Times New Roman'
                        run.font.size = Pt(10)
                        run.font.color.rgb = RGBColor(0, 0, 0)
                        run.bold = False
    if kind == 'main':
        intro = next(p for p in doc.paragraphs if p.text == 'Introduction')
        keywords = next(p for p in doc.paragraphs if p.text.startswith('Keywords:'))
        intro._p.addprevious(keywords._p)
        for p in doc.paragraphs:
            if p.text == 'Abstract':
                p.paragraph_format.page_break_before = True
                break
            p.paragraph_format.line_spacing = 1.15
    for section in doc.sections:
        for p in section.footer.paragraphs:
            for run in p.runs:
                run.font.name = 'Times New Roman'
                run.font.size = Pt(12)
                run.bold = False

