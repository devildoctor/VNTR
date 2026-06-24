export const W = 1280;
export const H = 720;

export const C = {
  ink: "#172033",
  muted: "#536074",
  light: "#F7F8FA",
  panel: "#FFFFFF",
  line: "#D9DEE8",
  teal: "#18A999",
  magenta: "#D956C9",
  amber: "#F3B562",
  indigo: "#6378D8",
  green: "#61D394",
  gray: "#6E7676",
  red: "#D96A72",
};

export const asset = (name) => `C:\\Users\\Think\\Desktop\\数据\\${name}`;
export const cropAsset = (name) =>
  `E:\\基因组\\项目\\dank\\outputs\\manual-20260529-irf2bpl\\presentations\\irf2bpl-plotting-tools\\assets\\${name}`;

export function bg(slide) {
  const s = slide.shapes.add({
    geometry: "rect",
    position: { left: 0, top: 0, width: W, height: H },
    fill: C.light,
    line: { fill: C.light, width: 0 },
  });
  s.sendToBack();
  return s;
}

export function text(slide, value, x, y, w, h, opts = {}) {
  const shape = slide.shapes.add({
    geometry: "rect",
    position: { left: x, top: y, width: w, height: h },
    fill: { type: "none" },
    line: { fill: C.light, width: 0 },
  });
  shape.text.style = {
    typeface: opts.typeface || "Microsoft YaHei",
    fontSize: opts.size || 20,
    bold: opts.bold || false,
    color: opts.color || C.ink,
    alignment: opts.align || "left",
    verticalAlignment: opts.valign || "top",
    lineSpacing: opts.leading || 1.08,
  };
  shape.text = value;
  return shape;
}

export function title(slide, value, subtitle) {
  text(slide, value, 64, 38, 870, 54, { size: 30, bold: true, color: C.ink, valign: "middle" });
  if (subtitle) text(slide, subtitle, 66, 92, 760, 34, { size: 14, color: C.muted });
  const rule = slide.shapes.add({
    geometry: "rect",
    position: { left: 64, top: 126, width: 1152, height: 1.5 },
    fill: C.line,
    line: { fill: C.line, width: 0 },
  });
  return rule;
}

export function footer(slide, n) {
  text(slide, "IRF2BPL plotting tools | PGGB, vg, TRviz", 64, 684, 560, 18, { size: 10, color: "#7A8494" });
  text(slide, String(n).padStart(2, "0"), 1160, 680, 56, 22, { size: 12, color: "#7A8494", align: "right" });
}

export function card(slide, x, y, w, h, opts = {}) {
  const s = slide.shapes.add({
    geometry: "roundRect",
    position: { left: x, top: y, width: w, height: h },
    fill: opts.fill || C.panel,
    line: { fill: opts.line || C.line, width: opts.lineWidth ?? 1 },
  });
  return s;
}

export function metric(slide, label, value, x, y, w, color) {
  card(slide, x, y, w, 92, { fill: "#FFFFFF" });
  text(slide, value, x + 18, y + 14, w - 36, 38, { size: 30, bold: true, color });
  text(slide, label, x + 18, y + 56, w - 36, 22, { size: 13, color: C.muted });
}

export function bulletList(slide, items, x, y, w, opts = {}) {
  const lineH = opts.lineH || 34;
  items.forEach((item, i) => {
    const cy = y + i * lineH;
    const dot = slide.shapes.add({
      geometry: "ellipse",
      position: { left: x, top: cy + 7, width: 9, height: 9 },
      fill: opts.color || C.teal,
      line: { fill: opts.color || C.teal, width: 0 },
    });
    text(slide, item, x + 22, cy, w - 22, lineH, { size: opts.size || 17, color: opts.textColor || C.ink });
  });
}

export function image(slide, path, x, y, w, h, opts = {}) {
  const dataUrl = `data:image/png;base64,${fs.readFileSync(path).toString("base64")}`;
  return slide.images.add({
    dataUrl,
    alt: opts.alt || path,
    position: { left: x, top: y, width: w, height: h },
    fit: opts.fit || "contain",
  });
}

export function pill(slide, label, x, y, w, color) {
  card(slide, x, y, w, 34, { fill: color, line: color, lineWidth: 0 });
  text(slide, label, x + 10, y + 7, w - 20, 18, { size: 12, bold: true, color: "#FFFFFF", align: "center" });
}

export function table(slide, rows, x, y, colW, rowH = 44) {
  rows.forEach((row, r) => {
    row.forEach((cell, c) => {
      const fill = r === 0 ? "#E9EDF5" : "#FFFFFF";
      card(slide, x + colW.slice(0, c).reduce((a, b) => a + b, 0), y + r * rowH, colW[c], rowH, {
        fill,
        line: C.line,
        lineWidth: 0.7,
      });
      text(slide, cell, x + colW.slice(0, c).reduce((a, b) => a + b, 0) + 10, y + r * rowH + 10, colW[c] - 20, rowH - 12, {
        size: r === 0 ? 13 : 14,
        bold: r === 0,
        color: r === 0 ? C.ink : C.muted,
      });
    });
  });
}
import fs from "node:fs";
