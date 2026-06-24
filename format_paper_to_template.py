from __future__ import annotations

import copy
import re
from pathlib import Path

from docx import Document
from docx.enum.section import WD_SECTION
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.oxml import OxmlElement
from docx.oxml.ns import qn
from docx.shared import Pt


TEMPLATE = Path("template.docx")
SOURCE = Path("paper_styled_base.docx")
OUT = Path("paper_formatted.docx")


def style_by_id(doc: Document, style_id: str):
    for style in doc.styles:
        if style.style_id == style_id:
            return style
    raise KeyError(style_id)


def set_run_font(run, east_asia: str, ascii_font: str, size_pt: float | None = None, bold=None):
    run.font.name = ascii_font
    if size_pt is not None:
        run.font.size = Pt(size_pt)
    if bold is not None:
        run.bold = bold
    rpr = run._element.get_or_add_rPr()
    rfonts = rpr.rFonts
    if rfonts is None:
        rfonts = OxmlElement("w:rFonts")
        rpr.append(rfonts)
    rfonts.set(qn("w:eastAsia"), east_asia)
    rfonts.set(qn("w:ascii"), ascii_font)
    rfonts.set(qn("w:hAnsi"), ascii_font)


def format_runs(paragraph, east_asia: str, ascii_font: str, size_pt: float, bold=None):
    for run in paragraph.runs:
        set_run_font(run, east_asia, ascii_font, size_pt, bold)


def clear_spacing_overrides(paragraph):
    fmt = paragraph.paragraph_format
    fmt.space_before = None
    fmt.space_after = None
    fmt.line_spacing = None
    fmt.first_line_indent = None
    fmt.left_indent = None
    fmt.right_indent = None


def looks_like_h1(text: str) -> bool:
    return bool(re.match(r"^\s*\d+\s+[\u4e00-\u9fffA-Za-z]", text))


def looks_like_h2(text: str) -> bool:
    return bool(re.match(r"^\s*\d+\.\d+\s*[\u4e00-\u9fffA-Za-z]", text))


def looks_like_h3(text: str) -> bool:
    return bool(re.match(r"^\s*\d+\.\d+\.\d+\s*[\u4e00-\u9fffA-Za-z]", text))


def is_caption(text: str) -> bool:
    if not re.match(r"^\s*[图表]\s*\d+[-\.]?\d*", text):
        return False
    if any(marker in text for marker in ("展示", "表明", "可以看出", "说明", "结果显示")):
        return False
    return len(text) <= 80


def copy_section_layout(template_doc: Document, doc: Document):
    src = template_doc.sections[0]
    for section in doc.sections:
        section.start_type = WD_SECTION.CONTINUOUS
        section.page_width = src.page_width
        section.page_height = src.page_height
        section.top_margin = src.top_margin
        section.bottom_margin = src.bottom_margin
        section.left_margin = src.left_margin
        section.right_margin = src.right_margin
        section.header_distance = src.header_distance
        section.footer_distance = src.footer_distance
        section.different_first_page_header_footer = False


def copy_first_header_footer(template_doc: Document, doc: Document):
    src = template_doc.sections[0]
    for section in doc.sections:
        section.header.is_linked_to_previous = False
        section.footer.is_linked_to_previous = False
        for child in list(section.header._element):
            section.header._element.remove(child)
        for child in list(section.footer._element):
            section.footer._element.remove(child)
        for child in src.header._element:
            section.header._element.append(copy.deepcopy(child))
        for child in src.footer._element:
            section.footer._element.append(copy.deepcopy(child))


def apply_paragraph_styles(doc: Document):
    styles = {
        "title": doc.styles["Subtitle"],
        "author": style_by_id(doc, "ad"),
        "abstract": style_by_id(doc, "af8"),
        "keywords": style_by_id(doc, "afa"),
        "body": doc.styles["Body Text"],
        "h1": doc.styles["Heading 1"],
        "h2": doc.styles["Heading 2"],
        "h3": doc.styles["Heading 3"],
        "caption": doc.styles["Caption"],
        "normal": doc.styles["Normal"],
    }

    nonempty_seen = 0
    in_references = False
    for paragraph in doc.paragraphs:
        text = paragraph.text.strip()
        clear_spacing_overrides(paragraph)

        if not text:
            paragraph.style = styles["normal"]
            continue

        nonempty_seen += 1

        if text in {"参 考 文 献", "参考文献", "REFERENCES", "References"}:
            in_references = True
            paragraph.style = styles["h1"]
            paragraph.alignment = WD_ALIGN_PARAGRAPH.CENTER
            format_runs(paragraph, "黑体", "Times New Roman", 10.5, True)
            continue

        if nonempty_seen <= 6 and ("基于离散编码" in text or text == "本科毕业设计（论文）"):
            paragraph.style = styles["title"]
            paragraph.alignment = WD_ALIGN_PARAGRAPH.CENTER
            format_runs(paragraph, "黑体", "Times New Roman", 22, True)
            continue

        if text in {"摘  要", "摘要", "ABSTRACT"}:
            paragraph.style = styles["h1"]
            paragraph.alignment = WD_ALIGN_PARAGRAPH.CENTER
            format_runs(paragraph, "黑体", "Times New Roman", 10.5, True)
            continue

        if text.startswith(("关 键 词", "关键词", "KEY WORDS", "KEYWORDS")):
            paragraph.style = styles["keywords"]
            paragraph.alignment = None
            format_runs(paragraph, "宋体", "Times New Roman", 9, False)
            continue

        if looks_like_h3(text):
            paragraph.style = styles["h3"]
            paragraph.alignment = None
            format_runs(paragraph, "宋体", "Times New Roman", 10.5, True)
            continue

        if looks_like_h2(text):
            paragraph.style = styles["h2"]
            paragraph.alignment = None
            format_runs(paragraph, "黑体", "Times New Roman", 10.5, True)
            continue

        if looks_like_h1(text):
            paragraph.style = styles["h1"]
            paragraph.alignment = None
            format_runs(paragraph, "黑体", "Times New Roman", 12, True)
            continue

        if is_caption(text):
            paragraph.style = styles["caption"]
            paragraph.alignment = WD_ALIGN_PARAGRAPH.CENTER
            format_runs(paragraph, "宋体", "Times New Roman", 9, False)
            continue

        if in_references:
            paragraph.style = styles["body"]
            paragraph.alignment = None
            format_runs(paragraph, "宋体", "Times New Roman", 10.5, False)
            continue

        if nonempty_seen <= 5 and re.search(r"朱松涛|学院|学号|专业|班级|指导教师", text):
            paragraph.style = styles["author"]
            paragraph.alignment = WD_ALIGN_PARAGRAPH.CENTER
            format_runs(paragraph, "仿宋_GB2312", "Times New Roman", 16, False)
            continue

        if paragraph.alignment == WD_ALIGN_PARAGRAPH.CENTER and len(text) < 30:
            paragraph.style = styles["normal"]
            format_runs(paragraph, "宋体", "Times New Roman", 10.5, False)
            continue

        paragraph.style = styles["body"]
        paragraph.alignment = WD_ALIGN_PARAGRAPH.JUSTIFY
        format_runs(paragraph, "宋体", "Times New Roman", 10.5, False)


def format_tables(doc: Document):
    for table in doc.tables:
        try:
            table.style = "Table Grid"
        except Exception:
            pass
        table.autofit = True
        for row in table.rows:
            for cell in row.cells:
                for paragraph in cell.paragraphs:
                    if paragraph.text.strip():
                        paragraph.style = doc.styles["Body Text"]
                        paragraph.alignment = WD_ALIGN_PARAGRAPH.CENTER if len(paragraph.text.strip()) < 20 else WD_ALIGN_PARAGRAPH.JUSTIFY
                        format_runs(paragraph, "宋体", "Times New Roman", 9, False)


def main():
    template_doc = Document(TEMPLATE)
    doc = Document(SOURCE)
    copy_section_layout(template_doc, doc)
    copy_first_header_footer(template_doc, doc)
    apply_paragraph_styles(doc)
    format_tables(doc)
    doc.save(OUT)
    print(f"wrote {OUT}")


if __name__ == "__main__":
    main()
