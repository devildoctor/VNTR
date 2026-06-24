import { bg, bulletList, C, card, footer, metric, text, title } from "./common.mjs";

export async function slide02(presentation) {
  const slide = presentation.slides.add();
  bg(slide);
  title(slide, "一页结论：三类工具各有清晰分工", "同一批 IRF2BPL 局部序列，在结构图和 motif 图中给出互补证据");

  card(slide, 68, 170, 350, 300, { fill: "#FFFFFF" });
  text(slide, "PGGB", 96, 198, 150, 28, { size: 24, bold: true, color: C.teal });
  text(slide, "主图工具", 96, 232, 160, 24, { size: 15, color: C.muted });
  bulletList(slide, [
    "从多条 FASTA 构建局部泛基因组图",
    "保守区保留成长节点，重复区形成短节点和分支",
    "最适合展示整体结构与复杂区位置",
  ], 96, 282, 286, { size: 16, color: C.teal, lineH: 46 });

  card(slide, 465, 170, 350, 300, { fill: "#FFFFFF" });
  text(slide, "vg", 493, 198, 150, 28, { size: 24, bold: true, color: C.indigo });
  text(slide, "图结构解析", 493, 232, 160, 24, { size: 15, color: C.muted });
  bulletList(slide, [
    "PGGB GFA 可转换成 vg JSON",
    "node / edge / path 更适合程序化解释",
    "也可从 MAFFT MSA 从头构图作方法对照",
  ], 493, 282, 286, { size: 16, color: C.indigo, lineH: 46 });

  card(slide, 862, 170, 350, 300, { fill: "#FFFFFF" });
  text(slide, "TRviz", 890, 198, 150, 28, { size: 24, bold: true, color: C.magenta });
  text(slide, "motif-level 展示", 890, 232, 200, 24, { size: 15, color: C.muted });
  bulletList(slide, [
    "不构图，直接拆解 repeat motif",
    "250-360 bp 区间最清楚",
    "CAG 主导，GCG/GCC/CAA 是关键 interruption",
  ], 890, 282, 286, { size: 16, color: C.magenta, lineH: 46 });

  metric(slide, "推荐主图", "PGGB + TRviz 250-360", 176, 525, 360, C.teal);
  metric(slide, "方法学补充", "vg-MSA 对照", 586, 525, 260, C.indigo);
  metric(slide, "后续方向", "TRGT reads 分型", 896, 525, 260, C.amber);
  footer(slide, 2);
  return slide;
}
