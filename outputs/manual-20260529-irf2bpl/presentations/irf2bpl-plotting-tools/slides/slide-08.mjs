import { bg, C, card, cropAsset, footer, image, text, title } from "./common.mjs";

export async function slide08(presentation) {
  const slide = presentation.slides.add();
  bg(slide);
  title(slide, "TRviz 区间选择：核心区比宽区间更可解释", "1-500 bp 和 360-460 bp 均混入更多非核心重复信息");

  card(slide, 60, 160, 360, 405, { fill: "#FFFFFF" });
  text(slide, "1-500 bp", 86, 188, 140, 24, { size: 22, bold: true, color: C.muted });
  image(slide, cropAsset("trviz_1_500_crop.png"), 86, 235, 310, 165, { fit: "contain" });
  text(slide, "包含侧翼序列，motif map 过于复杂，适合粗略定位，不适合作主图。", 88, 435, 280, 58, { size: 15, color: C.muted });

  card(slide, 460, 160, 360, 405, { fill: "#FFFFFF", line: C.magenta, lineWidth: 1.6 });
  text(slide, "250-360 bp", 486, 188, 170, 24, { size: 22, bold: true, color: C.magenta });
  image(slide, cropAsset("trviz_250_360_crop.png"), 486, 235, 310, 165, { fit: "contain" });
  text(slide, "CAG/GCG/GCC/CAA 结构最清楚，是重复核心区的推荐展示图。", 488, 435, 280, 58, { size: 15, color: C.ink });

  card(slide, 860, 160, 360, 405, { fill: "#FFFFFF" });
  text(slide, "360-460 bp", 886, 188, 170, 24, { size: 22, bold: true, color: C.muted });
  image(slide, cropAsset("trviz_360_460_crop.png"), 886, 235, 310, 165, { fit: "contain" });
  text(slide, "仍有 repeat 信号，但出现较多杂项 motif，可能是 repeat 与 flanking 混合。", 888, 435, 280, 58, { size: 15, color: C.muted });

  footer(slide, 8);
  return slide;
}
