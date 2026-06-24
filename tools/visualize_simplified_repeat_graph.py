#!/usr/bin/env python3
"""Build a self-contained HTML visualization for the simplified repeat graph."""

from __future__ import annotations

import argparse
import csv
import html
import json
import math
from collections import Counter, defaultdict
from dataclasses import dataclass
from pathlib import Path


MOTIF_COLORS = {
    "CAG": "#2f6fbb",
    "CAA": "#d89216",
    "GCG": "#3f8f5b",
    "GCC": "#8a63ad",
    "GCA": "#c24d55",
    "GAA": "#7c8b2e",
    "GAG": "#be6a3c",
    "TCG": "#348f8f",
    "GCT": "#7b6f5d",
    "AAG": "#4d76a1",
}


@dataclass
class Segment:
    name: str
    sequence: str
    tags: dict[str, str]


@dataclass
class Edge:
    source: str
    target: str
    support: int
    samples: list[str]


def parse_tag(field: str) -> tuple[str, str] | None:
    parts = field.split(":", 2)
    if len(parts) != 3:
        return None
    return parts[0], parts[2]


def parse_gfa(path: Path) -> tuple[dict[str, Segment], list[Edge], dict[str, dict[str, str]]]:
    segments: dict[str, Segment] = {}
    edges: list[Edge] = []
    paths: dict[str, dict[str, str]] = {}

    with path.open("r", encoding="utf-8") as handle:
        for line in handle:
            line = line.rstrip("\n")
            if not line:
                continue
            fields = line.split("\t")
            if fields[0] == "S" and len(fields) >= 3:
                tags = {}
                for value in fields[3:]:
                    parsed = parse_tag(value)
                    if parsed:
                        tags[parsed[0]] = parsed[1]
                segments[fields[1]] = Segment(fields[1], fields[2], tags)
            elif fields[0] == "L" and len(fields) >= 6:
                tags = {}
                for value in fields[6:]:
                    parsed = parse_tag(value)
                    if parsed:
                        tags[parsed[0]] = parsed[1]
                samples = [item for item in tags.get("SM", "").split(",") if item]
                support = int(tags.get("SC", len(samples) or 1))
                edges.append(Edge(fields[1], fields[3], support, samples))
            elif fields[0] == "P" and len(fields) >= 4:
                tags = {}
                for value in fields[4:]:
                    parsed = parse_tag(value)
                    if parsed:
                        tags[parsed[0]] = parsed[1]
                paths[fields[1]] = {"walk": fields[2], **tags}
    return segments, edges, paths


def read_tsv(path: Path) -> list[dict[str, str]]:
    if not path.exists():
        return []
    with path.open("r", encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def short_id(node_id: str) -> str:
    if node_id.startswith("PGGB_SPLIT_10"):
        return "left boundary"
    if node_id.startswith("PGGB_SPLIT_42"):
        return node_id.replace("PGGB_SPLIT_42_plus_", "right ")
    return node_id


def motif_counts_dict(value: str) -> dict[str, int]:
    counts: dict[str, int] = {}
    for item in value.split(";"):
        if not item:
            continue
        key, count = item.split("=", 1)
        counts[key] = int(count)
    return counts


def wrap_label(value: str, width: int = 22) -> list[str]:
    if len(value) <= width:
        return [value]
    lines: list[str] = []
    current = ""
    for part in value.replace("_", " _").split():
        candidate = (current + part).replace(" _", "_")
        if len(candidate) > width and current:
            lines.append(current)
            current = part.replace(" _", "_")
        else:
            current = candidate
    if current:
        lines.append(current)
    return lines[:3]


def svg_text(x: float, y: float, text: str, css_class: str = "") -> str:
    return f'<text x="{x:.1f}" y="{y:.1f}" class="{css_class}">{html.escape(text)}</text>'


def build_graph_svg(
    segments: dict[str, Segment],
    edges: list[Edge],
    allele_rows: list[dict[str, str]],
) -> str:
    repeat_blocks = [row["block_id"] for row in allele_rows]
    repeat_set = set(repeat_blocks)
    incoming: dict[str, list[Edge]] = defaultdict(list)
    outgoing: dict[str, list[Edge]] = defaultdict(list)
    for edge in edges:
        if edge.target in repeat_set and edge.source not in repeat_set:
            incoming[edge.target].append(edge)
        if edge.source in repeat_set and edge.target not in repeat_set:
            outgoing[edge.source].append(edge)

    left_nodes = sorted({edge.source for block in repeat_blocks for edge in incoming.get(block, [])})
    right_nodes = sorted({edge.target for block in repeat_blocks for edge in outgoing.get(block, [])})

    sorted_blocks = sorted(
        allele_rows,
        key=lambda row: (-int(row["sample_count"]), row["block_id"]),
    )

    row_gap = 54
    top = 70
    height = max(720, top + row_gap * max(len(sorted_blocks), len(right_nodes), 1) + 80)
    width = 1280
    left_x = 90
    block_x = 390
    right_x = 960
    node_h = 34
    block_w = 455

    left_pos = {
        node: (left_x, top + index * row_gap + 110)
        for index, node in enumerate(left_nodes)
    }
    right_pos = {
        node: (right_x, top + index * min(row_gap, 42) + 25)
        for index, node in enumerate(right_nodes)
    }
    block_pos = {
        row["block_id"]: (block_x, top + index * row_gap)
        for index, row in enumerate(sorted_blocks)
    }

    max_support = max([edge.support for edge in edges] + [1])
    parts = [
        f'<svg viewBox="0 0 {width} {height}" role="img" aria-label="Simplified repeat graph">',
        '<defs><marker id="arrow" markerWidth="8" markerHeight="8" refX="7" refY="3.5" orient="auto"><path d="M0,0 L8,3.5 L0,7 Z" fill="#7d8791"/></marker></defs>',
        svg_text(left_x, 32, "Left context", "axis-title"),
        svg_text(block_x, 32, "Repeat-block alleles", "axis-title"),
        svg_text(right_x, 32, "Right context", "axis-title"),
    ]

    def draw_edge(edge: Edge, src: tuple[float, float], dst: tuple[float, float]) -> None:
        sx, sy = src
        tx, ty = dst
        stroke = 1.5 + 7.5 * math.sqrt(edge.support / max_support)
        mx = (sx + tx) / 2
        path = f"M {sx:.1f} {sy:.1f} C {mx:.1f} {sy:.1f}, {mx:.1f} {ty:.1f}, {tx:.1f} {ty:.1f}"
        samples = ", ".join(edge.samples[:16])
        if len(edge.samples) > 16:
            samples += f", ... +{len(edge.samples) - 16}"
        parts.append(
            f'<path d="{path}" class="edge" stroke-width="{stroke:.2f}"><title>{html.escape(edge.source)} -> {html.escape(edge.target)} | support={edge.support} | {html.escape(samples)}</title></path>'
        )

    for block_id in repeat_blocks:
        bx, by = block_pos[block_id]
        for edge in incoming.get(block_id, []):
            if edge.source in left_pos:
                lx, ly = left_pos[edge.source]
                draw_edge(edge, (lx + 170, ly + node_h / 2), (bx, by + node_h / 2))
        for edge in outgoing.get(block_id, []):
            if edge.target in right_pos:
                rx, ry = right_pos[edge.target]
                draw_edge(edge, (bx + block_w, by + node_h / 2), (rx, ry + node_h / 2))

    for node, (x, y) in left_pos.items():
        support = segments.get(node, Segment(node, "", {})).tags.get("SC", "")
        parts.append(f'<rect x="{x}" y="{y}" width="170" height="{node_h}" rx="6" class="node context-node"></rect>')
        parts.append(svg_text(x + 10, y + 22, f"{short_id(node)} n={support}", "node-label"))

    for node, (x, y) in right_pos.items():
        support = segments.get(node, Segment(node, "", {})).tags.get("SC", "")
        parts.append(f'<rect x="{x}" y="{y}" width="220" height="{node_h}" rx="6" class="node context-node"></rect>')
        parts.append(svg_text(x + 10, y + 22, f"{short_id(node)} n={support}", "node-label"))

    for row in sorted_blocks:
        block_id = row["block_id"]
        x, y = block_pos[block_id]
        counts = motif_counts_dict(row["motif_counts"])
        sample_count = int(row["sample_count"])
        cags = counts.get("CAG", 0)
        fill = "#dfeaf7" if sample_count > 2 else "#f7efe4"
        parts.append(f'<rect x="{x}" y="{y}" width="{block_w}" height="{node_h}" rx="7" fill="{fill}" class="node repeat-node"></rect>')
        label = f"{block_id.split('_')[0]}  samples={sample_count}  units={row['repeat_units']}  CAG={cags}"
        parts.append(svg_text(x + 12, y + 22, label, "node-label strong"))
        motif_x = x + block_w - 145
        offset = 0
        for motif, count in sorted(counts.items(), key=lambda item: (-item[1], item[0]))[:4]:
            color = MOTIF_COLORS.get(motif, "#667085")
            w = 18 + min(42, count * 2)
            parts.append(f'<rect x="{motif_x + offset}" y="{y + 8}" width="{w}" height="18" rx="4" fill="{color}"><title>{motif}={count}</title></rect>')
            offset += w + 4

    parts.append("</svg>")
    return "\n".join(parts)


def build_motif_bar(pattern: str) -> str:
    motifs = [item for item in pattern.split(",") if item]
    pieces = []
    for motif in motifs:
        color = MOTIF_COLORS.get(motif, "#667085")
        pieces.append(f'<span class="motif-chip" style="background:{color}" title="{html.escape(motif)}"></span>')
    return "".join(pieces)


def render_html(
    segments: dict[str, Segment],
    edges: list[Edge],
    paths: dict[str, dict[str, str]],
    allele_rows: list[dict[str, str]],
    path_rows: list[dict[str, str]],
    output_path: Path,
) -> str:
    repeat_blocks = {row["block_id"] for row in allele_rows}
    graph_svg = build_graph_svg(segments, edges, allele_rows)
    data_json = json.dumps(
        {
            "alleles": allele_rows,
            "paths": path_rows,
        },
        ensure_ascii=False,
    )

    allele_table_rows = []
    for row in sorted(allele_rows, key=lambda item: (-int(item["sample_count"]), item["block_id"])):
        allele_table_rows.append(
            "<tr data-search=\"{search}\">"
            "<td><code>{block}</code></td><td>{samples}</td><td>{units}</td><td>{counts}</td>"
            "<td><div class=\"motif-bar\">{bar}</div></td><td>{sample_names}</td></tr>".format(
                search=html.escape(" ".join(row.values()).lower(), quote=True),
                block=html.escape(row["block_id"].split("_")[0]),
                samples=html.escape(row["sample_count"]),
                units=html.escape(row["repeat_units"]),
                counts=html.escape(row["motif_counts"]),
                bar=build_motif_bar(row["motif_pattern"]),
                sample_names=html.escape(row["samples"]),
            )
        )

    path_table_rows = []
    for row in sorted(path_rows, key=lambda item: item["sample"]):
        path_table_rows.append(
            "<tr data-search=\"{search}\">"
            "<td><code>{sample}</code></td><td><code>{block}</code></td><td>{units}</td><td>{counts}</td>"
            "<td><div class=\"motif-bar compact\">{bar}</div></td></tr>".format(
                search=html.escape(" ".join(row.values()).lower(), quote=True),
                sample=html.escape(row["sample"]),
                block=html.escape(row["block_id"].split("_")[0]),
                units=html.escape(row["repeat_units"]),
                counts=html.escape(row["motif_counts"]),
                bar=build_motif_bar(row["motif_pattern"]),
            )
        )

    css = """
    :root {
      color-scheme: light;
      --ink: #17212f;
      --muted: #667085;
      --line: #d8dee8;
      --panel: #f6f8fb;
      --accent: #2f6fbb;
      --repeat: #d89216;
    }
    * { box-sizing: border-box; }
    body {
      margin: 0;
      font-family: Inter, ui-sans-serif, system-ui, -apple-system, BlinkMacSystemFont, "Segoe UI", sans-serif;
      color: var(--ink);
      background: #ffffff;
    }
    header {
      padding: 22px 28px 12px;
      border-bottom: 1px solid var(--line);
      background: #fbfcfe;
      position: sticky;
      top: 0;
      z-index: 3;
    }
    h1 { margin: 0 0 10px; font-size: 24px; font-weight: 760; letter-spacing: 0; }
    .metrics { display: flex; flex-wrap: wrap; gap: 10px; }
    .metric {
      min-width: 130px;
      padding: 8px 10px;
      border: 1px solid var(--line);
      border-radius: 8px;
      background: #fff;
    }
    .metric span { display: block; color: var(--muted); font-size: 12px; }
    .metric strong { display: block; font-size: 18px; margin-top: 2px; }
    main { padding: 20px 28px 34px; }
    .toolbar {
      display: flex;
      align-items: center;
      gap: 12px;
      margin-bottom: 16px;
    }
    input[type="search"] {
      width: min(520px, 100%);
      padding: 9px 12px;
      border: 1px solid #b9c2d0;
      border-radius: 7px;
      font-size: 14px;
    }
    .legend { display: flex; flex-wrap: wrap; gap: 8px 14px; color: var(--muted); font-size: 12px; }
    .legend-item { display: inline-flex; align-items: center; gap: 6px; }
    .swatch { width: 14px; height: 10px; border-radius: 3px; display: inline-block; }
    section { margin-top: 18px; }
    h2 { font-size: 17px; margin: 0 0 10px; letter-spacing: 0; }
    .graph-wrap {
      overflow-x: auto;
      border: 1px solid var(--line);
      border-radius: 8px;
      background: #fff;
    }
    svg { width: 100%; min-width: 1100px; height: auto; display: block; }
    .edge { fill: none; stroke: #7d8791; stroke-opacity: .5; marker-end: url(#arrow); }
    .node { stroke: #44546a; stroke-opacity: .55; }
    .context-node { fill: #eef2f6; }
    .repeat-node { stroke-width: 1.2; }
    .axis-title { font-size: 14px; font-weight: 760; fill: #344054; }
    .node-label { font-size: 12px; fill: #17212f; }
    .strong { font-weight: 760; }
    table {
      width: 100%;
      border-collapse: collapse;
      table-layout: fixed;
      border: 1px solid var(--line);
      border-radius: 8px;
      overflow: hidden;
    }
    th, td {
      padding: 8px 9px;
      border-bottom: 1px solid var(--line);
      vertical-align: top;
      font-size: 12px;
      line-height: 1.35;
      overflow-wrap: anywhere;
    }
    th {
      position: sticky;
      top: 95px;
      background: #eef2f6;
      color: #344054;
      text-align: left;
      z-index: 2;
    }
    tbody tr:hover { background: #f9fbfd; }
    code { font-family: "Cascadia Mono", Consolas, monospace; font-size: 12px; }
    .motif-bar {
      display: flex;
      flex-wrap: wrap;
      gap: 2px;
      min-height: 18px;
      align-content: flex-start;
    }
    .motif-bar.compact { max-height: 44px; overflow: hidden; }
    .motif-chip {
      width: 9px;
      height: 16px;
      border-radius: 2px;
      display: inline-block;
    }
    .note {
      color: var(--muted);
      font-size: 12px;
      margin-top: 8px;
    }
    @media (max-width: 760px) {
      header { position: static; }
      main { padding: 16px; }
      .toolbar { align-items: flex-start; flex-direction: column; }
      th { position: static; }
    }
    """

    js = """
    const graphData = DATA_PLACEHOLDER;
    const search = document.querySelector('#search');
    const rows = [...document.querySelectorAll('tbody tr[data-search]')];
    const visibleCount = document.querySelector('#visibleCount');
    function updateFilter() {
      const q = search.value.trim().toLowerCase();
      let shown = 0;
      for (const row of rows) {
        const ok = !q || row.dataset.search.includes(q);
        row.style.display = ok ? '' : 'none';
        if (ok) shown += 1;
      }
      visibleCount.textContent = shown.toString();
    }
    search.addEventListener('input', updateFilter);
    updateFilter();
    """

    html_doc = f"""<!doctype html>
<html lang="zh-CN">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>Simplified Repeat Graph</title>
<style>{css}</style>
</head>
<body>
<header>
  <h1>Simplified Repeat Graph</h1>
  <div class="metrics">
    <div class="metric"><span>segments</span><strong>{len(segments)}</strong></div>
    <div class="metric"><span>repeat-block alleles</span><strong>{len(repeat_blocks)}</strong></div>
    <div class="metric"><span>links</span><strong>{len(edges)}</strong></div>
    <div class="metric"><span>paths</span><strong>{len(paths)}</strong></div>
    <div class="metric"><span>repeat units per path</span><strong>37</strong></div>
  </div>
</header>
<main>
  <div class="toolbar">
    <input id="search" type="search" placeholder="Filter by sample, block, motif count, or node id">
    <div class="legend">
      <span class="legend-item"><span class="swatch" style="background:#2f6fbb"></span>CAG</span>
      <span class="legend-item"><span class="swatch" style="background:#d89216"></span>CAA</span>
      <span class="legend-item"><span class="swatch" style="background:#3f8f5b"></span>GCG</span>
      <span class="legend-item"><span class="swatch" style="background:#8a63ad"></span>GCC</span>
      <span class="legend-item"><span class="swatch" style="background:#c24d55"></span>GCA</span>
      <span class="legend-item">visible rows: <strong id="visibleCount">0</strong></span>
    </div>
  </div>

  <section>
    <h2>Graph Structure</h2>
    <div class="graph-wrap">{graph_svg}</div>
    <div class="note">Edges are weighted by supporting path count. Repeat-block nodes are sorted by sample count.</div>
  </section>

  <section>
    <h2>Repeat-Block Alleles</h2>
    <table>
      <thead><tr><th style="width:90px">block</th><th style="width:82px">samples</th><th style="width:72px">units</th><th>motif counts</th><th style="width:230px">motif pattern</th><th>sample names</th></tr></thead>
      <tbody>{''.join(allele_table_rows)}</tbody>
    </table>
  </section>

  <section>
    <h2>Path Repeat Counts</h2>
    <table>
      <thead><tr><th style="width:130px">sample</th><th style="width:90px">block</th><th style="width:72px">units</th><th>motif counts</th><th style="width:260px">motif pattern</th></tr></thead>
      <tbody>{''.join(path_table_rows)}</tbody>
    </table>
  </section>
</main>
<script>{js.replace('DATA_PLACEHOLDER', data_json)}</script>
</body>
</html>
"""
    output_path.write_text(html_doc, encoding="utf-8", newline="\n")
    return html_doc


def main() -> None:
    parser = argparse.ArgumentParser(description="Visualize a simplified repeat-block GFA as HTML.")
    parser.add_argument("--gfa", type=Path, required=True, help="Simplified repeat graph GFA.")
    parser.add_argument("--alleles", type=Path, required=True, help="simplified_repeat_block_alleles.tsv.")
    parser.add_argument("--path-counts", type=Path, required=True, help="simplified_repeat_path_counts.tsv.")
    parser.add_argument("--output", type=Path, required=True, help="Output HTML path.")
    args = parser.parse_args()

    segments, edges, paths = parse_gfa(args.gfa)
    allele_rows = read_tsv(args.alleles)
    path_rows = read_tsv(args.path_counts)
    render_html(segments, edges, paths, allele_rows, path_rows, args.output)

    print(f"segments={len(segments)}")
    print(f"links={len(edges)}")
    print(f"paths={len(paths)}")
    print(f"repeat_block_alleles={len(allele_rows)}")
    print(f"path_count_rows={len(path_rows)}")
    print(f"wrote={args.output}")


if __name__ == "__main__":
    main()
