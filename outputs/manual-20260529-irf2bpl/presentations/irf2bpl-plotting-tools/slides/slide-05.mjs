import { bg, bulletList, C, card, footer, pill, text, title } from "./common.mjs";

function nodeBox(slide, id, seq, x, y, w, color) {
  card(slide, x, y, w, 78, { fill: "#FFFFFF", line: color, lineWidth: 1.5 });
  text(slide, `node ${id}`, x + 12, y + 10, w - 24, 20, { size: 13, bold: true, color });
  text(slide, seq, x + 12, y + 36, w - 24, 22, { size: 14, color: C.ink });
}

function connector(slide, x1, y, x2, color) {
  slide.shapes.add({
    geometry: "rect",
    position: { left: x1, top: y, width: x2 - x1, height: 3 },
    fill: color,
    line: { fill: color, width: 0 },
  });
}

export async function slide05(presentation) {
  const slide = presentation.slides.add();
  bg(slide);
  title(slide, "PGGB 图中的节点与边：重复区被拆成短 motif 节点", "node 是 DNA 片段，edge 是样本路径中的相邻关系，path 是一条输入序列的走法");

  nodeBox(slide, "42", "CAGCAGCAG... 108 bp", 80, 188, 250, C.teal);
  nodeBox(slide, "46", "GCC", 480, 150, 130, C.magenta);
  nodeBox(slide, "47", "GCCGCC", 480, 245, 150, C.magenta);
  nodeBox(slide, "48", "GCCGCCGCC...", 480, 340, 190, C.magenta);
  connector(slide, 330, 226, 480, C.line);
  connector(slide, 330, 226, 480, C.line);
  connector(slide, 330, 226, 480, C.line);
  text(slide, "同一个 shared node 后接多个 GCC 分支，说明不同 HPRC haplotype 在该处有不同 repeat 组合。", 735, 190, 385, 80, {
    size: 20,
    color: C.ink,
  });
  pill(slide, "repeat branch", 735, 300, 150, C.magenta);

  card(slide, 80, 500, 1080, 110, { fill: "#FFFFFF" });
  bulletList(slide, [
    "长节点：保守片段，例如 node 72 = 439 bp、node 57 = 313 bp。",
    "短节点：变异断点或重复单元，例如 CAG、CA、GCC、GCCGCC。",
    "分叉节点：edge 数多，通常对应 repeat copy number 或 motif interruption 差异。",
  ], 112, 528, 1000, { size: 17, lineH: 30, color: C.teal });
  footer(slide, 5);
  return slide;
}
