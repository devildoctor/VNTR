import { bg, C, card, footer, pill, text, title } from "./common.mjs";

function step(slide, label, detail, x, y, color) {
  card(slide, x, y, 188, 118, { fill: "#FFFFFF", line: color, lineWidth: 1.5 });
  text(slide, label, x + 18, y + 18, 152, 26, { size: 19, bold: true, color });
  text(slide, detail, x + 18, y + 54, 150, 44, { size: 13, color: C.muted });
}

function arrow(slide, x, y) {
  const line = slide.shapes.add({
    geometry: "rect",
    position: { left: x, top: y + 54, width: 46, height: 3 },
    fill: "#B6BFCC",
    line: { fill: "#B6BFCC", width: 0 },
  });
  const head = slide.shapes.add({
    geometry: "triangle",
    position: { left: x + 40, top: y + 47, width: 18, height: 18 },
    fill: "#B6BFCC",
    line: { fill: "#B6BFCC", width: 0 },
  });
  return [line, head];
}

export async function slide03(presentation) {
  const slide = presentation.slides.add();
  bg(slide);
  title(slide, "分析流程：同一批 FASTA，生成三种层级的图", "结构图定位复杂区，motif 图解释重复单元组成");

  step(slide, "输入数据", "Refs + HPRC\nIRF2BPL FASTA", 76, 194, C.ink);
  arrow(slide, 278, 194);
  step(slide, "PGGB", "多序列构图\nGFA / OG / PNG", 352, 194, C.teal);
  arrow(slide, 554, 194);
  step(slide, "vg", "GFA 转 JSON\n或 MSA 从头构图", 628, 194, C.indigo);
  arrow(slide, 830, 194);
  step(slide, "TRviz", "截取 repeat core\nmotif 热图", 904, 194, C.magenta);

  card(slide, 110, 400, 1060, 150, { fill: "#FFFFFF" });
  pill(slide, "为什么需要三套图", 140, 428, 160, C.amber);
  text(slide, "PGGB 回答“复杂结构在哪里”，vg 回答“节点和边如何被编码”，TRviz 回答“重复由哪些 motif 组成”。三者合在一起，才能把 IRF2BPL 的 CAG/GCG/GCC-rich 区域从结构、数据模型和生物解释三个层面讲清楚。", 142, 480, 960, 50, {
    size: 20,
    color: C.ink,
  });
  footer(slide, 3);
  return slide;
}
