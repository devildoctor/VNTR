import { bg, C, card, footer, table, text, title } from "./common.mjs";

export async function slide09(presentation) {
  const slide = presentation.slides.add();
  bg(slide);
  title(slide, "工具选择建议：结构图与 motif 图联合汇报", "PGGB 定位，vg 解释，TRviz 讲清楚重复单元");

  table(slide, [
    ["工具", "最佳用途", "本数据效果", "汇报定位"],
    ["PGGB", "局部泛基因组图", "结构清楚，复杂区集中", "主图"],
    ["vg", "node/edge/path 解析", "转换清楚；MSA 图更碎", "方法补充"],
    ["TRviz", "motif 组成展示", "250-360 bp 最清楚", "重复解释主图"],
    ["TRGT", "reads-level 分型", "需 HiFi BAM/CRAM", "后续验证"],
  ], 70, 164, [130, 300, 330, 230], 52);

  card(slide, 100, 482, 1030, 116, { fill: "#FFFFFF" });
  text(slide, "推荐讲法", 132, 510, 130, 26, { size: 22, bold: true, color: C.teal });
  text(slide, "先用 PGGB 展示 IRF2BPL 局部图的整体结构和左侧复杂区；再用 vg JSON 解释该图如何由 nodes、edges 和 paths 组成；最后用 TRviz 250-360 bp 图说明复杂区的生物学含义：CAG 主导，并混有 GCG/GCC/CAA interruption。", 270, 510, 800, 56, {
    size: 18,
    color: C.ink,
  });
  footer(slide, 9);
  return slide;
}
