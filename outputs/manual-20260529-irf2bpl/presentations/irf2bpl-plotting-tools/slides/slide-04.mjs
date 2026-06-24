import { bg, bulletList, C, card, cropAsset, footer, image, metric, text, title } from "./common.mjs";

export async function slide04(presentation) {
  const slide = presentation.slides.add();
  bg(slide);
  title(slide, "PGGB：最适合作为 IRF2BPL 局部泛基因组主图", "图中 47 条路径代表 2 条参考 + 45 条 HPRC 单倍型序列");

  image(slide, cropAsset("pggb_multiqc_crop.png"), 74, 184, 780, 300, {
    alt: "PGGB multi-path graph layout",
    fit: "contain",
  });
  card(slide, 888, 164, 310, 365, { fill: "#FFFFFF" });
  text(slide, "读图要点", 916, 194, 180, 26, { size: 22, bold: true, color: C.teal });
  bulletList(slide, [
    "大部分路径平行：整体共线、保守区较长",
    "左侧弯折/分叉：主要 repeat 与局部 indel 复杂区",
    "不是大规模重排，差异集中在短重复单元组合",
  ], 916, 248, 240, { size: 16, lineH: 54, color: C.teal });

  metric(slide, "nodes", "87", 92, 565, 150, C.teal);
  metric(slide, "edges", "127", 270, 565, 150, C.teal);
  metric(slide, "paths", "47", 448, 565, 150, C.teal);
  metric(slide, "max node", "439 bp", 626, 565, 170, C.teal);
  text(slide, "结论：PGGB 能在保持整体结构清晰的同时，把 CAG/GCG/GCC-rich 复杂区切成可解释的短节点和分支。", 846, 586, 330, 48, {
    size: 17,
    color: C.ink,
  });
  footer(slide, 4);
  return slide;
}
