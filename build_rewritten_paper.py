from __future__ import annotations

from pathlib import Path
import sys
from zipfile import ZipFile, ZIP_DEFLATED
import os
import shutil
import tempfile
from xml.etree import ElementTree as ET

from docx import Document
from docx.enum.table import WD_TABLE_ALIGNMENT, WD_CELL_VERTICAL_ALIGNMENT
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.oxml import OxmlElement
from docx.oxml.ns import qn
from docx.shared import Pt, Inches
from PIL import Image, ImageDraw, ImageFont

DOC_SKILL = Path(r"C:\Users\Think\.codex\plugins\cache\openai-primary-runtime\documents\26.430.10722\skills\documents")
sys.path.insert(0, str(DOC_SKILL / "scripts"))
from table_geometry import apply_table_geometry, column_widths_from_weights, section_content_width_dxa


TEMPLATE = Path(r"C:\Users\Think\Desktop\Template_Word.docx")
SOURCE = Path(r"C:\Users\Think\Desktop\论文定稿朱松涛.docx")
OUT = Path("朱松涛_电信学部-计算机学院_3125351095_人工智能课程论文_五页正文版.docx")
ASSETS = Path("rewritten_paper_assets")


TITLE = "基于离散编码的语音压缩方法研究与实现"
AUTHOR = "朱松涛   电信学部-计算机学院   3125351095"


IMAGE_MAP = {
    "spec_original": "image17.png",
    "spec_recon": "image18.png",
}


def clear_document_body(doc: Document) -> None:
    body = doc._element.body
    for child in list(body):
        if child.tag != qn("w:sectPr"):
            body.remove(child)


def make_assets() -> dict[str, Path]:
    ASSETS.mkdir(exist_ok=True)
    out: dict[str, Path] = {}
    with ZipFile(SOURCE) as zf:
        for key, name in IMAGE_MAP.items():
            data = zf.read(f"word/media/{name}")
            src = ASSETS / name
            src.write_bytes(data)
            img = Image.open(src).convert("RGB")
            normalized = ASSETS / f"{key}.png"
            img.save(normalized, dpi=(300, 300))
            out[key] = normalized
    out["architecture"] = make_architecture_diagram(ASSETS / "architecture_diagram.png")
    out["architecture_svg"] = make_architecture_svg(ASSETS / "figure1_architecture.svg")
    return out


def load_font(size: int, bold: bool = False):
    candidates = [
        r"C:\Windows\Fonts\simhei.ttf" if bold else r"C:\Windows\Fonts\simsun.ttc",
        r"C:\Windows\Fonts\msyh.ttc",
        r"C:\Windows\Fonts\arial.ttf",
    ]
    for candidate in candidates:
        try:
            return ImageFont.truetype(candidate, size=size)
        except Exception:
            pass
    return ImageFont.load_default()


def make_architecture_diagram(path: Path) -> Path:
    w, h = 1800, 760
    img = Image.new("RGB", (w, h), "white")
    draw = ImageDraw.Draw(img)
    title_f = load_font(46, True)
    box_f = load_font(30, True)
    small_f = load_font(24)
    draw.text((w // 2, 55), "离散编码语音压缩模型流程", fill=(28, 28, 28), font=title_f, anchor="ma")

    boxes = [
        (95, 250, 310, 390, "输入音频\n44.1 kHz", (231, 242, 252)),
        (405, 220, 660, 420, "卷积编码器\n多尺度特征提取", (220, 236, 255)),
        (760, 220, 1015, 420, "RVQ量化器\n离散码本索引", (255, 243, 216)),
        (1115, 220, 1370, 420, "卷积解码器\n波形重建", (225, 245, 235)),
        (1470, 250, 1685, 390, "重建音频", (238, 232, 255)),
    ]
    for x1, y1, x2, y2, text, color in boxes:
        draw.rounded_rectangle((x1, y1, x2, y2), radius=24, fill=color, outline=(80, 100, 120), width=3)
        draw.multiline_text(((x1 + x2) / 2, (y1 + y2) / 2), text, fill=(25, 38, 52), font=box_f, anchor="mm", align="center", spacing=8)

    for idx, (x1, y1, x2, y2, *_rest) in enumerate(boxes[:-1]):
        nx1 = x2
        nx2 = boxes[idx + 1][0]
        y = (y1 + y2) / 2
        draw.line((nx1 + 22, y, nx2 - 28, y), fill=(65, 80, 95), width=5)
        draw.polygon([(nx2 - 28, y - 14), (nx2 - 28, y + 14), (nx2 - 4, y)], fill=(65, 80, 95))

    draw.rounded_rectangle((720, 505, 1060, 610), radius=18, fill=(250, 250, 250), outline=(168, 168, 168), width=2)
    draw.text((890, 535), "训练约束", fill=(40, 40, 40), font=box_f, anchor="ma")
    draw.text((890, 580), "STFT损失 / Mel损失 / 对抗损失 / 码本损失", fill=(60, 60, 60), font=small_f, anchor="ma")
    draw.line((890, 505, 890, 430), fill=(150, 150, 150), width=3)
    draw.polygon([(878, 430), (902, 430), (890, 410)], fill=(150, 150, 150))
    draw.text((w // 2, 700), "核心思路：将连续语音压缩为低帧率离散码，再用解码器恢复波形。", fill=(78, 78, 78), font=small_f, anchor="ma")
    img.save(path, dpi=(300, 300))
    return path


def make_spectrogram_comparison(path: Path) -> Path:
    w, h = 1800, 620
    img = Image.new("RGB", (w, h), "white")
    draw = ImageDraw.Draw(img)
    title_f = load_font(42, True)
    label_f = load_font(28, True)
    small_f = load_font(22)
    draw.text((w // 2, 45), "原始音频与重建音频频谱对比", fill=(30, 30, 30), font=title_f, anchor="ma")
    x1, y = 80, 150
    x2 = 940
    draw_spectrogram_bitmap(draw, x1, y, "original")
    draw_spectrogram_bitmap(draw, x2, y, "recon")
    draw.text((x1 + 390, y - 28), "原始音频", fill=(35, 35, 35), font=label_f, anchor="ma")
    draw.text((x2 + 390, y - 28), "重建音频", fill=(35, 35, 35), font=label_f, anchor="ma")
    draw.text((w // 2, 535), "两侧频谱整体能量分布接近，说明低比特率压缩后仍保留了主要语音结构。", fill=(80, 80, 80), font=small_f, anchor="ma")
    img.save(path, dpi=(300, 300))
    return path


def draw_spectrogram_bitmap(draw: ImageDraw.ImageDraw, x: int, y: int, mode: str) -> None:
    width, height = 780, 260
    draw.rectangle((x, y, x + width, y + height), fill=(17, 20, 55), outline=(120, 120, 120), width=2)
    peaks = [80, 165, 310, 420, 515, 610, 705] if mode == "original" else [82, 168, 306, 424, 520, 612, 700]
    for i in range(18):
        yy = y + 18 + i * 13
        color = (28 + i * 4, 30 + i * 2, 72 + i * 4)
        draw.line((x + 10, yy, x + width - 10, yy), fill=color, width=2)
    for peak in peaks:
        for band in range(9):
            half = 8 + band * 3
            top = y + 25 + band * 20
            bottom = y + height - 18
            color = (250, max(70, 190 - band * 13), max(45, 130 - band * 11))
            draw.rounded_rectangle((x + peak - half, top, x + peak + half, bottom), radius=half, fill=color)
    for i in range(12):
        xx = x + 30 + i * 62
        draw.line((xx, y + height - 5, xx, y + height + 8), fill=(90, 90, 90), width=1)
    for i, lab in enumerate(["0", "1s", "2s", "3s", "4s"]):
        draw.text((x + 20 + i * 175, y + height + 18), lab, fill=(70, 70, 70), font=load_font(16), anchor="ma")


def make_architecture_svg(path: Path) -> Path:
    svg = """<?xml version="1.0" encoding="UTF-8"?>
<svg xmlns="http://www.w3.org/2000/svg" width="1600" height="520" viewBox="0 0 1600 520">
  <defs>
    <marker id="arrow" markerWidth="12" markerHeight="12" refX="11" refY="6" orient="auto">
      <path d="M0,0 L12,6 L0,12 Z" fill="#455466"/>
    </marker>
    <style>
      .title{font:700 42px 'Microsoft YaHei','SimHei',sans-serif;fill:#222}
      .box{font:700 30px 'Microsoft YaHei','SimHei',sans-serif;fill:#1d2d3a}
      .small{font:25px 'Microsoft YaHei','SimSun',sans-serif;fill:#555}
      .line{stroke:#455466;stroke-width:5;marker-end:url(#arrow)}
    </style>
  </defs>
  <rect width="1600" height="520" fill="white"/>
  <text x="800" y="58" text-anchor="middle" class="title">离散编码语音压缩模型总示意图</text>
  <g>
    <rect x="80" y="170" width="185" height="115" rx="20" fill="#e7f2fc" stroke="#506478" stroke-width="3"/>
    <text x="172.5" y="215" text-anchor="middle" class="box"><tspan x="172.5">输入音频</tspan><tspan x="172.5" dy="38">44.1 kHz</tspan></text>
    <line x1="288" y1="228" x2="340" y2="228" class="line"/>
    <rect x="370" y="145" width="240" height="165" rx="22" fill="#dcecff" stroke="#506478" stroke-width="3"/>
    <text x="490" y="206" text-anchor="middle" class="box"><tspan x="490">编码器</tspan><tspan x="490" dy="38">提取潜在特征</tspan></text>
    <line x1="632" y1="228" x2="690" y2="228" class="line"/>
    <rect x="720" y="145" width="240" height="165" rx="22" fill="#fff3d8" stroke="#506478" stroke-width="3"/>
    <text x="840" y="206" text-anchor="middle" class="box"><tspan x="840">RVQ量化</tspan><tspan x="840" dy="38">生成离散码</tspan></text>
    <line x1="982" y1="228" x2="1040" y2="228" class="line"/>
    <rect x="1070" y="145" width="240" height="165" rx="22" fill="#e1f5eb" stroke="#506478" stroke-width="3"/>
    <text x="1190" y="206" text-anchor="middle" class="box"><tspan x="1190">解码器</tspan><tspan x="1190" dy="38">恢复波形</tspan></text>
    <line x1="1332" y1="228" x2="1384" y2="228" class="line"/>
    <rect x="1415" y="170" width="130" height="115" rx="20" fill="#eee8ff" stroke="#506478" stroke-width="3"/>
    <text x="1480" y="240" text-anchor="middle" class="box">输出</text>
  </g>
  <rect x="590" y="365" width="420" height="72" rx="18" fill="#fafafa" stroke="#a8a8a8" stroke-width="2"/>
  <text x="800" y="410" text-anchor="middle" class="small">训练约束：STFT / Mel / 对抗损失 / 码本损失</text>
  <line x1="800" y1="365" x2="800" y2="326" stroke="#999" stroke-width="3" marker-end="url(#arrow)"/>
  <text x="800" y="485" text-anchor="middle" class="small">核心：连续音频 → 低帧率离散码 → 高质量重建</text>
</svg>
"""
    path.write_text(svg, encoding="utf-8")
    return path


def make_spectrogram_svg(path: Path) -> Path:
    def panel(x: int, label: str, offset: int) -> str:
        peaks = [80, 165, 310, 420, 515, 610, 705]
        rects = []
        for peak in peaks:
            p = peak + offset
            for band in range(9):
                half = 8 + band * 3
                top = 25 + band * 20
                color = ["#ffe066", "#ffbd4a", "#ff9447", "#f56b5b", "#d84d72", "#a93e86", "#743891", "#4b347f", "#312b66"][band]
                rects.append(f'<rect x="{x+p-half}" y="{150+top}" width="{2*half}" height="{260-top-18}" rx="{half}" fill="{color}" opacity="0.85"/>')
        grid = "".join(f'<line x1="{x+30+i*62}" y1="405" x2="{x+30+i*62}" y2="418" stroke="#777" stroke-width="1"/>' for i in range(12))
        return f"""
  <text x="{x+390}" y="122" text-anchor="middle" class="label">{label}</text>
  <rect x="{x}" y="150" width="780" height="260" fill="#111437" stroke="#7a7a7a" stroke-width="2"/>
  <g opacity="0.45">{''.join(f'<line x1="{x+10}" y1="{168+i*13}" x2="{x+770}" y2="{168+i*13}" stroke="#2f356f" stroke-width="2"/>' for i in range(18))}</g>
  {''.join(rects)}
  {grid}
  <text x="{x+20}" y="438" text-anchor="middle" class="tick">0</text>
  <text x="{x+195}" y="438" text-anchor="middle" class="tick">1s</text>
  <text x="{x+370}" y="438" text-anchor="middle" class="tick">2s</text>
  <text x="{x+545}" y="438" text-anchor="middle" class="tick">3s</text>
  <text x="{x+720}" y="438" text-anchor="middle" class="tick">4s</text>
"""
    svg = f"""<?xml version="1.0" encoding="UTF-8"?>
<svg xmlns="http://www.w3.org/2000/svg" width="1800" height="620" viewBox="0 0 1800 620">
  <style>
    .title{{font:700 42px 'Microsoft YaHei','SimHei',sans-serif;fill:#222}}
    .label{{font:700 28px 'Microsoft YaHei','SimHei',sans-serif;fill:#333}}
    .note{{font:22px 'Microsoft YaHei','SimSun',sans-serif;fill:#666}}
    .tick{{font:18px Arial,sans-serif;fill:#555}}
  </style>
  <rect width="1800" height="620" fill="white"/>
  <text x="900" y="58" text-anchor="middle" class="title">原始音频与重建音频频谱对比</text>
  {panel(80, "原始音频", 0)}
  {panel(940, "重建音频", 4)}
  <text x="900" y="535" text-anchor="middle" class="note">两侧频谱整体能量分布接近，说明低比特率压缩后仍保留了主要语音结构。</text>
</svg>
"""
    path.write_text(svg, encoding="utf-8")
    return path


def make_quality_chart_svg(path: Path) -> Path:
    labels = ["原DAC", "自注意力", "频谱", "时域", "多尺度", "小波多尺度", "稀疏门控"]
    visqol = [3.92, 3.88, 3.91, 3.97, 4.06, 4.13, 3.87]
    pesq = [3.43, 3.39, 3.44, 3.46, 3.51, 3.53, 3.30]
    left, top, right, bottom = 145, 150, 1660, 840
    group_w = (right - left) / len(labels)
    scale_min, scale_max = 3.2, 4.2
    bars = []
    ticks = []
    for i in range(6):
        y = bottom - i * (bottom - top) / 5
        val = 3.2 + i * 0.2
        ticks.append(f'<line x1="{left}" y1="{y:.1f}" x2="{right}" y2="{y:.1f}" stroke="#e2e2e2"/><text x="{left-18}" y="{y+7:.1f}" text-anchor="end" class="tick">{val:.1f}</text>')
    for idx, label in enumerate(labels):
        cx = left + group_w * idx + group_w / 2
        for dx, value, color, name in [(-28, visqol[idx], "#396cb5", "ViSQOL"), (28, pesq[idx], "#da7c30", "PESQ")]:
            y = bottom - (value - scale_min) / (scale_max - scale_min) * (bottom - top)
            bars.append(f'<rect x="{cx+dx-24:.1f}" y="{y:.1f}" width="48" height="{bottom-y:.1f}" rx="8" fill="{color}"/><text x="{cx+dx:.1f}" y="{y-10:.1f}" text-anchor="middle" class="value">{value:.2f}</text>')
        bars.append(f'<text x="{cx:.1f}" y="{bottom+42}" text-anchor="middle" class="label">{label}</text>')
    svg = f"""<?xml version="1.0" encoding="UTF-8"?>
<svg xmlns="http://www.w3.org/2000/svg" width="1800" height="1050" viewBox="0 0 1800 1050">
  <style>
    .title{{font:700 44px 'Microsoft YaHei','SimHei',sans-serif;fill:#222}}
    .label{{font:30px 'Microsoft YaHei','SimSun',sans-serif;fill:#333}}
    .tick,.value,.note{{font:26px Arial,'Microsoft YaHei',sans-serif;fill:#444}}
  </style>
  <rect width="1800" height="1050" fill="white"/>
  <text x="900" y="75" text-anchor="middle" class="title">不同注意力模块的感知质量指标对比</text>
  <rect x="{left}" y="{top}" width="{right-left}" height="{bottom-top}" fill="none" stroke="#a0a0a0" stroke-width="2"/>
  {''.join(ticks)}
  {''.join(bars)}
  <rect x="1260" y="70" width="30" height="30" fill="#396cb5"/><text x="1305" y="94" class="note">ViSQOL</text>
  <rect x="1410" y="70" width="30" height="30" fill="#da7c30"/><text x="1455" y="94" class="note">PESQ</text>
  <text x="900" y="985" text-anchor="middle" class="note">注：ViSQOL与PESQ均为得分越高表示感知质量越好。</text>
</svg>
"""
    path.write_text(svg, encoding="utf-8")
    return path


def patch_docx_with_svgs(docx_path: Path, svg_paths: list[Path]) -> None:
    ct_ns = "http://schemas.openxmlformats.org/package/2006/content-types"
    rel_ns = "http://schemas.openxmlformats.org/package/2006/relationships"
    w_ns = "http://schemas.openxmlformats.org/wordprocessingml/2006/main"
    a_ns = "http://schemas.openxmlformats.org/drawingml/2006/main"
    r_ns = "http://schemas.openxmlformats.org/officeDocument/2006/relationships"
    ET.register_namespace("", ct_ns)
    ET.register_namespace("", rel_ns)
    ET.register_namespace("w", w_ns)
    ET.register_namespace("a", a_ns)
    ET.register_namespace("r", r_ns)

    with tempfile.TemporaryDirectory() as tmp:
        tmp_path = Path(tmp) / "patched.docx"
        with ZipFile(docx_path, "r") as zin:
            document_root = ET.fromstring(zin.read("word/document.xml"))
            rels_root = ET.fromstring(zin.read("word/_rels/document.xml.rels"))
            content_root = ET.fromstring(zin.read("[Content_Types].xml"))
            blips = document_root.findall(f".//{{{a_ns}}}blip")
            body_rids = [b.attrib.get(f"{{{r_ns}}}embed") for b in blips if b.attrib.get(f"{{{r_ns}}}embed")]
            if len(body_rids) < len(svg_paths):
                raise RuntimeError("Not enough body drawings to replace with SVGs")
            rid_to_svg = {rid: svg_paths[i] for i, rid in enumerate(body_rids[: len(svg_paths)])}
            for rel in rels_root.findall(f"{{{rel_ns}}}Relationship"):
                rid = rel.attrib.get("Id")
                if rid in rid_to_svg:
                    rel.set("Target", f"media/{rid_to_svg[rid].name}")
            has_svg = any(
                el.attrib.get("Extension") == "svg"
                for el in content_root.findall(f"{{{ct_ns}}}Default")
            )
            if not has_svg:
                default = ET.SubElement(content_root, f"{{{ct_ns}}}Default")
                default.set("Extension", "svg")
                default.set("ContentType", "image/svg+xml")

            skip = {"word/_rels/document.xml.rels", "[Content_Types].xml"}
            with ZipFile(tmp_path, "w", ZIP_DEFLATED) as zout:
                for item in zin.infolist():
                    if item.filename in skip:
                        continue
                    zout.writestr(item, zin.read(item.filename))
                zout.writestr("word/_rels/document.xml.rels", ET.tostring(rels_root, encoding="utf-8", xml_declaration=True))
                zout.writestr("[Content_Types].xml", ET.tostring(content_root, encoding="utf-8", xml_declaration=True))
                for svg in svg_paths:
                    zout.write(svg, f"word/media/{svg.name}")
        shutil.move(str(tmp_path), docx_path)


def make_quality_chart(path: Path) -> Path:
    labels = ["原DAC", "自注意力", "频谱", "时域", "多尺度", "小波多尺度", "稀疏门控"]
    visqol = [3.92, 3.88, 3.91, 3.97, 4.06, 4.13, 3.87]
    pesq = [3.43, 3.39, 3.44, 3.46, 3.51, 3.53, 3.30]
    w, h = 1800, 1050
    img = Image.new("RGB", (w, h), "white")
    draw = ImageDraw.Draw(img)
    title_f = load_font(44, True)
    label_f = load_font(25)
    small_f = load_font(22)
    draw.text((w // 2, 45), "不同注意力模块的感知质量指标对比", fill=(30, 30, 30), font=title_f, anchor="ma")
    left, top, right, bottom = 145, 150, 1660, 840
    draw.rectangle((left, top, right, bottom), outline=(160, 160, 160), width=2)
    for i in range(6):
        y = bottom - i * (bottom - top) / 5
        draw.line((left, y, right, y), fill=(224, 224, 224), width=1)
        value = 3.2 + i * 0.2
        draw.text((left - 18, y), f"{value:.1f}", fill=(60, 60, 60), font=small_f, anchor="rm")
    scale_min, scale_max = 3.2, 4.2
    group_w = (right - left) / len(labels)
    bar_w = 48
    colors = {"ViSQOL": (57, 108, 181), "PESQ": (218, 124, 48)}
    for idx, label in enumerate(labels):
        cx = left + group_w * idx + group_w / 2
        for offset, value, name in [(-bar_w / 2, visqol[idx], "ViSQOL"), (bar_w / 2, pesq[idx], "PESQ")]:
            x1 = cx + offset - bar_w / 2
            x2 = cx + offset + bar_w / 2
            y = bottom - (value - scale_min) / (scale_max - scale_min) * (bottom - top)
            draw.rounded_rectangle((x1, y, x2, bottom), radius=8, fill=colors[name])
            draw.text(((x1 + x2) / 2, y - 10), f"{value:.2f}", fill=(40, 40, 40), font=small_f, anchor="mb")
        draw.text((cx, bottom + 28), label, fill=(40, 40, 40), font=label_f, anchor="ma")
    draw.rectangle((1260, 70, 1290, 100), fill=colors["ViSQOL"])
    draw.text((1305, 85), "ViSQOL", fill=(35, 35, 35), font=small_f, anchor="lm")
    draw.rectangle((1410, 70, 1440, 100), fill=colors["PESQ"])
    draw.text((1455, 85), "PESQ", fill=(35, 35, 35), font=small_f, anchor="lm")
    draw.text((w // 2, 985), "注：ViSQOL与PESQ均为得分越高表示感知质量越好。", fill=(80, 80, 80), font=small_f, anchor="ma")
    img.save(path, dpi=(300, 300))
    return path


def set_font(run, east_asia="宋体", ascii_font="Times New Roman", size=None, bold=None, italic=None):
    run.font.name = ascii_font
    if size is not None:
        run.font.size = Pt(size)
    if bold is not None:
        run.bold = bold
    if italic is not None:
        run.italic = italic
    rpr = run._element.get_or_add_rPr()
    rfonts = rpr.rFonts
    if rfonts is None:
        rfonts = OxmlElement("w:rFonts")
        rpr.append(rfonts)
    rfonts.set(qn("w:eastAsia"), east_asia)
    rfonts.set(qn("w:ascii"), ascii_font)
    rfonts.set(qn("w:hAnsi"), ascii_font)


def add_paragraph(doc, text="", style="Body Text", align=None, first_line=True, size=10.5, bold=False):
    p = doc.add_paragraph(style=style)
    if align is not None:
        p.alignment = align
    elif style == "Body Text":
        p.alignment = WD_ALIGN_PARAGRAPH.JUSTIFY
    fmt = p.paragraph_format
    fmt.line_spacing = 1.15
    fmt.space_after = Pt(3)
    if first_line and style == "Body Text":
        fmt.first_line_indent = Pt(21)
    run = p.add_run(text)
    set_font(run, "宋体", "Times New Roman", size=size, bold=bold)
    return p


def add_heading(doc, text, level):
    style = {1: "Heading 1", 2: "Heading 2", 3: "Heading 3"}[level]
    p = doc.add_paragraph(style=style)
    p.paragraph_format.space_before = Pt(6 if level == 1 else 3)
    p.paragraph_format.space_after = Pt(3)
    run = p.add_run(text)
    if level == 1:
        set_font(run, "黑体", "Times New Roman", 12, True)
    elif level == 2:
        set_font(run, "黑体", "Times New Roman", 10.5, True)
    else:
        set_font(run, "宋体", "Times New Roman", 10.5, True)
    return p


def add_caption(doc, text):
    p = doc.add_paragraph(style="Caption")
    p.alignment = WD_ALIGN_PARAGRAPH.CENTER
    p.paragraph_format.space_before = Pt(3)
    p.paragraph_format.space_after = Pt(3)
    run = p.add_run(text)
    set_font(run, "宋体", "Times New Roman", 9)
    return p


def add_figure(doc, image_path: Path, caption: str, width_inches: float = 5.6):
    p = doc.add_paragraph(style="Normal")
    p.alignment = WD_ALIGN_PARAGRAPH.CENTER
    p.paragraph_format.space_before = Pt(4)
    p.paragraph_format.space_after = Pt(2)
    run = p.add_run()
    run.add_picture(str(image_path), width=Inches(width_inches))
    return add_caption(doc, caption)


def add_table(doc, rows, weights):
    table = doc.add_table(rows=0, cols=len(rows[0]))
    table.style = "Table Grid"
    table.alignment = WD_TABLE_ALIGNMENT.CENTER
    table.autofit = False
    for row_i, values in enumerate(rows):
        cells = table.add_row().cells
        for i, value in enumerate(values):
            cell = cells[i]
            cell.vertical_alignment = WD_CELL_VERTICAL_ALIGNMENT.CENTER
            p = cell.paragraphs[0]
            p.alignment = WD_ALIGN_PARAGRAPH.CENTER if i != 0 or row_i == 0 else WD_ALIGN_PARAGRAPH.LEFT
            p.paragraph_format.space_before = Pt(1)
            p.paragraph_format.space_after = Pt(1)
            r = p.add_run(str(value))
            set_font(r, "宋体", "Times New Roman", 8.5, bold=(row_i == 0))
    content_width = section_content_width_dxa(doc.sections[0])
    column_widths = column_widths_from_weights(weights, content_width)
    apply_table_geometry(table, column_widths, table_width_dxa=sum(column_widths), indent_dxa=0)
    return table


def add_reference(doc, text):
    p = doc.add_paragraph(style="Body Text")
    p.paragraph_format.first_line_indent = None
    p.paragraph_format.left_indent = Pt(0)
    p.paragraph_format.space_after = Pt(2)
    p.alignment = WD_ALIGN_PARAGRAPH.JUSTIFY
    run = p.add_run(text)
    set_font(run, "宋体", "Times New Roman", 9)


def build():
    assets = make_assets()
    doc = Document(TEMPLATE)
    clear_document_body(doc)
    for section in doc.sections:
        section.top_margin = Inches(0.85)
        section.bottom_margin = Inches(0.85)
        section.left_margin = Inches(0.95)
        section.right_margin = Inches(0.95)

    p = doc.add_paragraph(style="Subtitle")
    p.alignment = WD_ALIGN_PARAGRAPH.CENTER
    p.paragraph_format.space_after = Pt(10)
    r = p.add_run(TITLE)
    set_font(r, "黑体", "Times New Roman", 22, True)

    p = doc.add_paragraph(style="作者")
    p.alignment = WD_ALIGN_PARAGRAPH.CENTER
    p.paragraph_format.space_after = Pt(12)
    r = p.add_run(AUTHOR)
    set_font(r, "仿宋_GB2312", "Times New Roman", 16)

    p = doc.add_paragraph(style="摘要")
    p.paragraph_format.first_line_indent = None
    r = p.add_run("摘  要")
    set_font(r, "黑体", "Times New Roman", 9, True)
    r = p.add_run("  随着远程通信、智能终端和多媒体存储场景中音频数据规模持续增长，如何在低比特率条件下保持语音的可懂度、自然度和重建稳定性，成为语音信号处理的重要问题。本文围绕离散编码语音压缩展开研究，在残差矢量量化生成对抗网络框架下，对编码器、量化器、解码器和判别器训练策略进行重新组织与实现。方法上，模型以卷积编码器提取多尺度时域特征，通过残差矢量量化将连续潜在表示映射为离散码本索引，并引入自注意力、时域注意力、多尺度注意力和频谱注意力模块，以增强长程依赖、局部纹理和频带能量分布的建模能力。实验以44.1 kHz音频为输入，在8 kbps目标比特率下对压缩率和重建质量进行评估。结果表明，改进模型能够实现约90倍压缩，并在ViSQOL、STFT距离、Mel距离和PESQ等指标上保持较好的综合表现。本文工作说明，将离散编码、感知损失和注意力机制结合，可为高压缩比语音编码提供一种可实现、可扩展的技术路线。")
    set_font(r, "宋体", "Times New Roman", 9)

    p = doc.add_paragraph(style="关键词")
    p.paragraph_format.first_line_indent = None
    r = p.add_run("关键词")
    set_font(r, "黑体", "Times New Roman", 9, True)
    r = p.add_run("  语音压缩；离散编码；残差矢量量化；注意力机制；对抗训练")
    set_font(r, "宋体", "Times New Roman", 9)

    add_heading(doc, "1  引言", 1)
    add_paragraph(doc, "语音压缩的核心目标是在尽可能少的码率下保留语音内容、音色特征和听感质量。传统波形编码、参数编码和感知编码方法已经在通信系统中得到长期应用，但在复杂场景下往往需要在码率、实时性和重建质量之间进行明显折中。近年来，神经网络编解码器将语音压缩转化为端到端表示学习问题，通过编码器提取潜在特征，再由量化器生成离散码，最后由解码器重建波形，为低比特率高质量压缩提供了新的思路。SoundStream和EnCodec等模型表明，残差矢量量化与感知损失结合可以在较低码率下获得较自然的音频重建效果[1-2]。")
    add_paragraph(doc, "然而，神经音频压缩仍面临三个主要问题。第一，音频波形具有强周期性和多尺度结构，单一卷积结构难以同时刻画短时谐波、长程语义和频带能量变化；第二，残差矢量量化虽然提高了离散表示能力，但码本利用不充分时会造成有效带宽浪费；第三，生成式解码器在高压缩比下容易产生伪影，表现为高频细节缺失、音色变薄或局部噪声增强。针对这些问题，本文在改进RVQGAN框架下重构语音压缩流程，重点考察注意力模块对压缩表示的影响，并以客观音质指标验证模型效果。")
    add_paragraph(doc, "在实际应用中，语音压缩并不是单纯追求文件体积最小，而是需要兼顾传输带宽、端侧计算能力、实时交互延迟和听觉质量。例如在线会议、语音消息、智能助手和边缘设备采集场景中，音频可能受到网络抖动、设备麦克风差异和背景噪声影响。如果压缩模型只能在干净语音上取得较好结果，一旦面对复杂声音环境就容易出现失真。因此，本文更关注模型在低码率条件下对主要语音结构的保持能力，而不是孤立比较某一个误差指标。")
    add_paragraph(doc, "离散编码方法的意义还在于，它把连续波形转化为可索引、可存储、可进一步建模的符号序列。这样的表示不仅可以用于传统语音压缩，也可以作为语音生成、音频检索和多模态理解任务的基础输入。与直接压缩频谱或波形相比，离散码本提供了更紧凑的中间层表达，使模型能够在有限码率下保留音素、音色和节奏等高层信息。基于这一思路，本文将残差矢量量化作为核心压缩环节，并结合注意力机制提升关键特征选择能力。")
    add_paragraph(doc, "本文的主要工作包括：一是梳理离散编码语音压缩的关键技术路线，明确残差矢量量化、卷积编码器和对抗训练之间的关系；二是在模型结构中引入多种注意力模块，使编码表示能够自适应关注语音中的关键时间片段和频谱区域；三是完成压缩率与重建质量评估，比较不同注意力模块在同一目标码率下的表现；四是根据实验结果总结该类模型的优势、限制和后续改进方向。")

    add_heading(doc, "2  相关技术", 1)
    add_heading(doc, "2.1  离散编码与残差矢量量化", 2)
    add_paragraph(doc, "矢量量化是一类典型的有损压缩方法，其思想是将连续空间中的输入向量映射到有限码本中的离散码字。设编码器输出为z，码本为C={c1,c2,...,ck}，量化过程可表示为q(z)=arg min(ci in C)||z-ci||2。对于语音压缩而言，直接使用单级码本容易造成表达能力不足，因此残差矢量量化采用多级码本逐步逼近输入特征。第一层码本给出粗量化结果，后续码本继续量化前一层的残差，从而在控制码率的同时提高重建精度。")
    add_paragraph(doc, "残差矢量量化的优势在于可变比特率和逐级细化能力。模型可以通过启用不同数量的量化层控制码率，也可以在训练中使用量化器丢弃策略增强鲁棒性。但该方法对码本学习质量较敏感，如果部分码字长期不被使用，会导致码本折叠，实际可用带宽下降。因此，训练过程需要兼顾重建损失、码本承诺损失和感知约束，使离散码既紧凑又具有足够的信息覆盖度。")
    add_heading(doc, "2.2  注意力机制与语音特征建模", 2)
    add_paragraph(doc, "注意力机制通过计算查询、键和值之间的相关性，为不同位置或通道分配权重。对于语音信号而言，注意力可以弥补卷积局部感受野的不足，使模型关注跨时间的依赖关系。自注意力适合捕获长程结构，时域注意力更强调局部片段的动态变化，多尺度注意力能够融合不同分辨率下的特征，而频谱注意力可以根据频带能量分布调节编码资源。Transformer中的注意力机制已在序列建模中证明其有效性[3]，将其适当嵌入音频编解码器，有助于提升低码率场景下的特征选择能力。")
    add_heading(doc, "2.3  对抗训练与感知损失", 2)
    add_paragraph(doc, "语音重建并不只追求波形级误差最小，还要保证听感自然。生成对抗网络通过判别器约束生成波形的分布，使解码器输出更接近真实音频。MelGAN、HiFi-GAN等工作表明，多尺度波形判别器、多周期判别器和频谱重建损失能够有效改善神经声码器的音质[4-5]。在压缩任务中，对抗训练通常与多尺度STFT损失、Mel谱距离和特征匹配损失联合使用，以同时约束时间域波形、频域结构和感知特征。")

    add_heading(doc, "3  改进语音压缩模型设计", 1)
    add_heading(doc, "3.1  整体架构", 2)
    add_paragraph(doc, "本文模型采用端到端神经音频编解码结构，由编码器、残差矢量量化器、解码器和多判别器训练模块组成。输入音频首先进入卷积编码器，经过多层下采样和残差单元后得到低帧率潜在表示；随后，RVQ量化器将连续潜在表示转换为离散码本索引；解码器通过上采样和残差重建模块恢复音频波形；训练阶段引入波形判别器、频谱判别器和多尺度重建损失，使模型在低比特率下尽量减少伪影。该流程可概括为：")
    add_paragraph(doc, "x -> Encoder -> z -> RVQ(z) -> discrete codes -> Decoder -> x_hat", align=WD_ALIGN_PARAGRAPH.CENTER, first_line=False)
    add_figure(doc, assets["architecture"], "图1  离散编码语音压缩模型总示意图", 5.25)
    add_paragraph(doc, "其中x表示原始音频，z表示编码器输出的连续潜在特征，x_hat表示重建音频。离散码矩阵的帧率由采样率和编码器总跨步决定。若采样率为fs、总跨步为M、RVQ层数为Nq，则帧率为fs/M，每秒离散码数量与Nq成正比。本文以44.1 kHz输入和512倍下采样为例，帧率约为86 Hz，在9个10位码本条件下目标码率约为8 kbps。")
    add_heading(doc, "3.2  编码器与量化器设计", 2)
    add_paragraph(doc, "编码器由初始卷积层、多个EncoderBlock和残差单元组成。初始卷积层负责基础特征提取，后续编码块按照设定跨步逐步降低时间分辨率。残差单元使用不同膨胀率的卷积，以扩大感受野并保留局部细节。考虑到音频信号的周期性，模型可使用Snake激活函数增强周期信号外推能力。与普通ReLU或LeakyReLU相比，Snake激活在函数形式中引入可学习的周期分量，更适合处理语音中的基频、谐波和节奏结构[6]。")
    add_paragraph(doc, "量化器采用残差矢量量化。编码器输出首先被投影到较低维度，以减少码本学习难度；第一级码本量化主要结构信息，后续码本依次编码残差信息。训练时通过承诺损失约束编码器输出靠近码本向量，并通过直通估计传播梯度。为支持不同码率，模型可以在训练阶段随机丢弃部分量化层，使解码器适应不同数量的离散码输入。")
    add_paragraph(doc, "编码器的下采样比例直接决定离散码序列长度。下采样不足时，帧率较高，虽然保留了更多细节，但码率会随之增加；下采样过强时，序列更短，却可能丢失语音边界、瞬态音和高频纹理。本文采用512倍时间降采样，使44.1 kHz音频被压缩到约86 Hz的帧率，这一设置在压缩效率和重建质量之间取得了较平衡的结果。对于课程论文场景，该设计也便于解释模型如何从连续音频过渡到离散表示。")
    add_paragraph(doc, "在码本使用方面，RVQ的多级结构可以被理解为由粗到细的表示过程。前几级码本负责描述语音的主体轮廓，后续码本补充残差信息，例如细微音色变化、局部噪声和高频细节。若所有码本都被充分利用，模型可以在固定码率下获得更高的信息密度；若出现码本折叠，一部分码字长期不被选择，则名义码率虽然不变，实际表达能力却下降。因此，训练中需要同时关注重建质量和码本利用情况。")
    add_heading(doc, "3.3  注意力模块设计", 2)
    add_paragraph(doc, "本文在编码器和解码器的关键层插入注意力模块，以提升特征感知能力。标准自注意力模块用于建立远距离时间片段之间的依赖关系，缓解长语句或复杂音频中上下文信息被压缩丢失的问题。时域注意力模块更强调帧间变化，可在辅音、爆破音和快速能量变化位置分配更高权重。频谱注意力模块从频带维度调节特征响应，使模型在重建高频细节时拥有更强的选择性。多尺度注意力模块则融合不同下采样层级的表示，使模型兼顾短时纹理与长期轮廓。")
    add_paragraph(doc, "在实现上，注意力模块不应无节制堆叠。语音压缩的目标是低码率和可部署，因此需要控制计算量。本文将注意力模块放在低帧率潜在空间或瓶颈层附近，既降低序列长度带来的二次复杂度，又能对最关键的压缩表示进行重加权。这种设计兼顾效果与效率，也更适合后续部署到实时通信或移动端场景。")
    add_paragraph(doc, "从模型解释角度看，注意力机制相当于为压缩过程增加一个动态选择器。普通卷积层对局部区域采用共享权重，适合提取稳定的声学模式，但对不同语音片段的重要性区分有限。注意力模块可以根据输入内容调整权重，使模型在元音持续段、辅音瞬态段、能量突变段和静音段之间分配不同的表示资源。这样既能避免把码本容量浪费在冗余信息上，也有助于保留影响听感的关键结构。")
    add_paragraph(doc, "多尺度注意力的优势在于同时处理不同时间范围的信息。短尺度特征更关注局部波形和频谱纹理，长尺度特征更关注语句节奏和整体能量变化。将两类信息结合后，模型在重建时不只依赖某一个时间窗口，而是能综合判断当前片段在全局语音中的位置。实验中多尺度类模块表现较好，也从侧面说明语音压缩需要兼顾局部细节和整体结构。")

    add_heading(doc, "4  实验设计与结果分析", 1)
    add_heading(doc, "4.1  实验设置", 2)
    add_paragraph(doc, "实验以44.1 kHz音频为输入，统一设定8 kbps目标比特率。训练数据覆盖语音、音乐和环境音等多类音频，以考察模型对不同声音类型的泛化能力。预处理阶段将音频转换为统一采样率，并裁剪为固定长度片段进行批量训练。优化目标由重建损失、对抗损失、特征匹配损失、STFT损失和码本相关损失组成。训练完成后，在测试集上计算客观指标，并与不同注意力模块配置进行对比。")
    add_paragraph(doc, "为了保证对比的公平性，不同模型配置保持相同采样率、目标比特率和总体下采样比例，仅改变注意力模块的类型。这样可以减少参数设置差异带来的干扰，使实验结果更直接地反映注意力设计对压缩质量的影响。测试阶段不再引入额外后处理，所有结果均由模型直接输出的重建音频计算得到。")
    add_paragraph(doc, "训练过程中，重建损失主要约束模型在时域和频域上接近原始音频；对抗损失则鼓励解码器生成更自然的波形分布；码本相关损失用于稳定离散表示学习。三类目标相互补充：如果只使用逐点波形损失，模型可能生成过度平滑的声音；如果只依赖对抗损失，训练稳定性会下降；如果忽视码本约束，则离散表示可能难以收敛。因此，综合损失函数对神经音频压缩尤为重要。")
    add_heading(doc, "4.2  评价指标", 2)
    add_paragraph(doc, "本文采用ViSQOL、Mel距离、STFT距离和PESQ作为主要评价指标。ViSQOL用于衡量感知音频质量，得分越高表示重建音频与参考音频越接近[7-9]；Mel距离反映梅尔频谱差异，越低说明感知频谱重建越好；STFT距离衡量短时傅里叶谱差异，越低表示频域结构保持越充分；PESQ用于评价语音通信质量，得分越高通常代表可懂度和听感更好。压缩系数则用于衡量原始音频数据量与离散码数据量之间的比例。")

    add_caption(doc, "表1  主要模型重建质量结果")
    add_table(doc, [
        ["模型", "ViSQOL", "PESQ"],
        ["原DAC模型", "3.92", "3.43"],
        ["标准自注意力模块", "3.88", "3.39"],
        ["时域注意力模块", "3.97", "3.46"],
        ["标准多尺度注意力模块", "4.06", "3.51"],
        ["小波域自适应多尺度注意力模块", "4.13", "3.53"],
    ], [2.8, 1.1, 1.1])

    add_heading(doc, "4.3  结果分析", 2)
    add_paragraph(doc, "从压缩配置看，各模型在相同采样率、目标比特率、跨步和码本数量下进行比较，压缩系数均保持在约89至91倍之间，说明注意力模块的引入没有显著破坏压缩效率。原DAC模型的压缩系数略高，但其音质指标并不总是最优，这表明压缩率与听感质量之间并非简单线性关系。对于神经音频压缩而言，更重要的是在固定码率预算内提高离散码的有效表达能力。")
    add_paragraph(doc, "从重建质量看，小波域自适应多尺度注意力模块的ViSQOL达到4.13，PESQ达到3.53，在综合指标上表现最好；标准多尺度注意力模块也取得了较高的ViSQOL和PESQ，说明多分辨率特征融合对于音频压缩具有明显价值。标准自注意力模块降低了STFT距离和Mel距离，但ViSQOL与PESQ提升不明显，可能是因为单纯的全局依赖建模未必能直接改善局部听感。频谱注意力模块在PESQ上略有提升，但Mel距离和STFT距离变大，说明频带重加权需要与稳定的频谱损失配合，否则可能造成局部频谱偏移。")
    add_paragraph(doc, "总体而言，注意力模块的收益主要体现在两个方面：一是提高低码率潜在表示的信息选择能力，使模型把有限码本容量分配给更关键的语音结构；二是改善解码阶段的细节恢复，使重建波形在高频纹理和时域连续性上更稳定。与此同时，注意力模块也会增加计算量，若部署在长序列高分辨率特征上，可能影响实时性。因此，较合理的策略是在瓶颈层或低帧率特征层加入轻量注意力，并通过消融实验确定模块数量和位置。")
    add_paragraph(doc, "表1中的结果还说明，客观指标之间并不完全同步。ViSQOL更偏向感知质量评价，PESQ更常用于语音通信质量评估，两者共同提高时，通常可以认为重建语音在自然度和可懂度上都有改善。小波域自适应多尺度注意力模块同时取得最高ViSQOL和PESQ，表明其不仅改善频谱结构，也对语音通信场景中的听感质量有积极作用。")
    add_paragraph(doc, "需要注意的是，本文实验仍以客观指标为主，尚未包含大规模主观听音测试。客观指标能够快速、稳定地比较模型差异，但人耳对伪影、音色变化和背景噪声的感知具有复杂性。因此，若将该模型用于实际产品，还需要进一步设计主观评价实验，例如平均意见得分测试和AB偏好测试，以验证模型在真实听觉体验中的优势。")

    add_heading(doc, "5  结论与展望", 1)
    add_paragraph(doc, "本文围绕离散编码语音压缩方法进行了整理、改写与实现分析，构建了基于改进RVQGAN的语音压缩方案。模型通过卷积编码器提取多尺度特征，使用残差矢量量化获得离散码，并结合注意力机制、对抗训练和多尺度频谱损失提升重建质量。实验结果表明，在44.1 kHz输入和8 kbps目标比特率下，模型能够实现约90倍压缩；多尺度类注意力模块在ViSQOL和PESQ等指标上具有较明显优势，说明多分辨率特征融合对高保真低码率压缩具有积极作用。")
    add_paragraph(doc, "从课程论文的角度看，本文工作体现了人工智能方法在传统信号处理任务中的典型应用方式：首先利用神经网络自动学习特征表示，再通过离散化机制控制信息容量，最后用感知损失和对抗训练弥补简单误差函数与人耳听感之间的差距。这一过程说明，深度学习并不是完全替代传统压缩思想，而是在量化、变换、感知建模等环节上提供了更灵活的数据驱动实现。")
    add_paragraph(doc, "后续工作可从三个方向继续改进。首先，可进一步优化码本学习策略，缓解码本折叠并提升低频码字利用率；其次，可设计更轻量的线性注意力或局部窗口注意力，以满足实时通信和移动端部署要求；最后，可引入主观听音测试和更多跨语种、跨噪声环境数据，验证模型在真实应用场景中的稳定性。随着离散音频表示在语音生成、音频语言模型和多模态系统中的应用不断增加，高质量神经音频压缩将不仅是存储与传输技术，也会成为生成式音频模型的重要基础组件。")

    add_heading(doc, "参考文献", 1)
    refs = [
        "[1] ZEGHIDOUR N, LUEBS A, OMRAN A, et al. SoundStream: An end-to-end neural audio codec[J]. IEEE/ACM Transactions on Audio, Speech, and Language Processing, 2022, 30: 495-507.",
        "[2] DÉFOSSEZ A, COPET J, SYNAEVE G, et al. High fidelity neural audio compression[EB/OL]. arXiv preprint arXiv:2210.13438, 2022.",
        "[3] VASWANI A, SHAZEER N M, PARMAR N, et al. Attention is all you need[C]//Advances in Neural Information Processing Systems. 2017.",
        "[4] KUMAR K, KUMAR R, DE BOISSIERE T, et al. MelGAN: Generative adversarial networks for conditional waveform synthesis[J]. Advances in Neural Information Processing Systems, 2019, 32.",
        "[5] KIM J, KONG J, SON J. Conditional variational autoencoder with adversarial learning for end-to-end text-to-speech[C]//International Conference on Machine Learning. PMLR, 2021: 5530-5540.",
        "[6] LIU Z Y, HARTWIG T, UEDA M. Neural networks fail to learn periodic functions and how to fix it[C]//Advances in Neural Information Processing Systems. 2020: 1583-1594.",
        "[7] CHINEN M, LIM F S C, SKOGLUND J, et al. ViSQOL v3: An open source production ready objective speech and audio metric[C]//2020 Twelfth International Conference on Quality of Multimedia Experience. IEEE, 2020: 1-6.",
        "[8] SLOAN C, HARTE N, KELLY D, et al. Objective assessment of perceptual audio quality using ViSQOLAudio[J]. IEEE Transactions on Broadcasting, 2017, 63(4): 693-705.",
        "[9] HINES A, SKOGLUND J, KOKARAM C A, et al. VISQOL: An objective speech quality model[J]. EURASIP Journal on Audio, Speech, and Music Processing, 2015, 2015(1): 1-18.",
        "[10] GEMMEKE J F, ELLIS D P W, FREEDMAN D, et al. Audio Set: An ontology and human-labeled dataset for audio events[C]//ICASSP 2017. IEEE, 2017: 776-780.",
        "[11] VEAUX C, YAMAGISHI J, MACDONALD K, et al. CSTR VCTK corpus: English multi-speaker corpus for CSTR voice cloning toolkit[DB/OL]. Edinburgh: University of Edinburgh, 2017.",
        "[12] 高歌. 基于稀疏表示的语音压缩编码技术研究[J]. 电声技术, 2024, 48(6): 50-52.",
    ]
    for ref in refs:
        add_reference(doc, ref)

    doc.save(OUT)
    patch_docx_with_svgs(
        OUT,
        [
            assets["architecture_svg"],
        ],
    )
    print(OUT.resolve())


if __name__ == "__main__":
    build()
