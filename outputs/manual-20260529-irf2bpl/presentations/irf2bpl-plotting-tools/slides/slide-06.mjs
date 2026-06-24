import { bg, C, card, footer, table, text, title } from "./common.mjs";

export async function slide06(presentation) {
  const slide = presentation.slides.add();
  bg(slide);
  title(slide, "vg：同一工具可做格式转换，也可从 MSA 从头构图", "本项目中 vg 的价值主要是把图结构显式化，方便解释 node/edge/path");

  card(slide, 72, 170, 500, 350, { fill: "#FFFFFF" });
  text(slide, "模式 A：读取 PGGB GFA", 102, 205, 320, 28, { size: 22, bold: true, color: C.indigo });
  text(slide, "vg convert -g PGGB.gfa\nvg view -j graph.vg", 104, 258, 330, 68, {
    size: 20,
    color: C.ink,
    typeface: "Consolas",
  });
  text(slide, "此时 vg 基本不重新构图，只是把 GFA 的 S/L/P 转成 JSON 的 node/edge/path。", 104, 360, 390, 70, {
    size: 17,
    color: C.muted,
  });

  card(slide, 708, 170, 500, 350, { fill: "#FFFFFF" });
  text(slide, "模式 B：从 MAFFT MSA 构图", 738, 205, 350, 28, { size: 22, bold: true, color: C.teal });
  text(slide, "mafft FASTA > MSA\nvg construct -M MSA -m 32", 740, 258, 390, 68, {
    size: 20,
    color: C.ink,
    typeface: "Consolas",
  });
  text(slide, "MSA 中一致片段形成节点，差异/gap 形成分支；-m 32 让图更碎，但便于学习构图细节。", 740, 360, 390, 70, {
    size: 17,
    color: C.muted,
  });

  table(slide, [
    ["指标", "PGGB-to-vg", "vg-MSA"],
    ["nodes", "87", "155"],
    ["edges", "127", "197"],
    ["paths", "47", "47"],
    ["max node", "439 bp", "32 bp"],
  ], 280, 555, [180, 260, 220], 34);
  footer(slide, 6);
  return slide;
}
