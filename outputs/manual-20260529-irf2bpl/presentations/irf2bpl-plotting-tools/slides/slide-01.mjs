import { bg, card, C, metric, pill, text } from "./common.mjs";

export async function slide01(presentation) {
  const slide = presentation.slides.add();
  bg(slide);
  pill(slide, "IRF2BPL repeat visualization", 76, 64, 236, C.teal);
  text(slide, "IRF2BPL 重复序列\n制图工具效果汇报", 76, 122, 760, 142, {
    size: 42,
    bold: true,
    color: C.ink,
  });
  text(slide, "基于 HPRC 与参考序列的局部泛基因组图、variation graph 与 motif-level 可视化比较", 80, 292, 760, 54, {
    size: 20,
    color: C.muted,
  });
  card(slide, 835, 82, 330, 378, { fill: "#FFFFFF" });
  text(slide, "核心结论", 862, 112, 250, 30, { size: 22, bold: true });
  text(slide, "PGGB 适合作主图；vg 适合解析 node/edge/path；TRviz 最适合解释 CAG/GCG/GCC/CAA motif 组成。", 862, 160, 260, 124, {
    size: 18,
    color: C.muted,
  });
  metric(slide, "PGGB nodes / edges / paths", "87 / 127 / 47", 80, 438, 300, C.teal);
  metric(slide, "vg-MSA nodes / edges / paths", "155 / 197 / 47", 410, 438, 310, C.indigo);
  metric(slide, "TRviz repeat core", "250-360 bp", 750, 438, 300, C.magenta);
  text(slide, "2026-05-29", 80, 652, 220, 20, { size: 12, color: "#7A8494" });
  return slide;
}
