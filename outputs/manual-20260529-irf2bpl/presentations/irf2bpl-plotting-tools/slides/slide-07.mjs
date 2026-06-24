import { bg, C, card, cropAsset, footer, image, text, title } from "./common.mjs";

export async function slide07(presentation) {
  const slide = presentation.slides.add();
  bg(slide);
  title(slide, "TRviz：把重复区从碱基序列翻译成 motif 积木图", "250-360 bp 区间最能解释 PGGB/vg 中的 repeat 分支");

  image(slide, cropAsset("trviz_250_360_crop.png"), 56, 166, 770, 414, {
    alt: "TRviz 250-360 motif plot",
    fit: "contain",
  });
  card(slide, 860, 158, 330, 430, { fill: "#FFFFFF" });
  text(slide, "250-360 bp motif 统计", 890, 190, 260, 26, { size: 21, bold: true, color: C.magenta });
  const rows = [
    ["CAG", "640", C.gray],
    ["GCG", "356", C.magenta],
    ["GCC", "225", C.green],
    ["CAA", "176", C.amber],
    ["GCA", "88", C.indigo],
  ];
  rows.forEach((r, i) => {
    const y = 250 + i * 48;
    slide.shapes.add({
      geometry: "rect",
      position: { left: 895, top: y + 5, width: 26, height: 20 },
      fill: r[2],
      line: { fill: r[2], width: 0 },
    });
    text(slide, r[0], 936, y, 80, 28, { size: 20, bold: true, color: C.ink });
    text(slide, r[1], 1065, y, 80, 28, { size: 20, color: C.muted, align: "right" });
  });
  text(slide, "结论：CAG 是主重复单元，GCG/GCC/CAA 构成主要 interruption；样本间存在 motif 拷贝数和排列差异。", 890, 520, 250, 54, {
    size: 15,
    color: C.muted,
  });
  footer(slide, 7);
  return slide;
}
