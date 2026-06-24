#!/usr/bin/env python3
"""
Build a path-aware de Bruijn graph viewer from FASTA sequences.

Each FASTA record is treated as one path. Identical k-mers are merged as graph
nodes, and identical k-mer transitions are merged as graph edges. The generated
HTML keeps every input sequence as a selectable path over the shared graph.
"""

from __future__ import annotations

import argparse
import html
import json
import math
from collections import Counter, defaultdict
from pathlib import Path


DNA = set("ACGT")


def read_fasta_records(path: Path):
    name = None
    buf: list[str] = []
    with path.open(encoding="utf-8", errors="replace") as handle:
        for raw in handle:
            line = raw.strip()
            if not line:
                continue
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(buf).upper()
                name = line[1:].strip() or path.stem
                buf = []
            else:
                buf.append(line)
    if name is not None:
        yield name, "".join(buf).upper()


def sample_name(path: Path, header: str, multi_record: bool):
    stem = path.stem
    stem = stem.replace(".IRF2BPL.DNA", "")
    if multi_record:
        safe_header = header.split()[0].replace("|", "_").replace("/", "_")
        return f"{stem}:{safe_header}"
    return stem


def iter_fasta_files(inputs: list[Path], recursive: bool):
    suffixes = {".fa", ".fasta", ".fna"}
    files: list[Path] = []
    for item in inputs:
        if item.is_dir():
            iterator = item.rglob("*") if recursive else item.glob("*")
            files.extend(p for p in iterator if p.is_file() and p.suffix.lower() in suffixes)
        elif item.is_file():
            files.append(item)
    return sorted(set(files))


def kmers_for_path(seq: str, k: int):
    out = []
    for i in range(0, len(seq) - k + 1):
        kmer = seq[i : i + k]
        if set(kmer) <= DNA:
            out.append(kmer)
    return out


def build_graph(fasta_files: list[Path], k: int):
    nodes: set[str] = set()
    edge_support: Counter[tuple[str, str]] = Counter()
    node_support_paths: defaultdict[str, set[str]] = defaultdict(set)
    edge_support_paths: defaultdict[tuple[str, str], set[str]] = defaultdict(set)
    path_edge_ids: dict[str, list[int]] = {}
    path_node_ids: dict[str, list[int]] = {}
    path_meta: dict[str, dict] = {}

    raw_paths: dict[str, list[str]] = {}
    for fasta in fasta_files:
        records = list(read_fasta_records(fasta))
        multi = len(records) > 1
        for header, seq in records:
            pname = sample_name(fasta, header, multi)
            kpath = kmers_for_path(seq, k)
            if len(kpath) < 2:
                continue
            raw_paths[pname] = kpath
            path_meta[pname] = {
                "file": str(fasta),
                "header": header,
                "length": len(seq),
                "kmers": len(kpath),
            }
            for km in kpath:
                nodes.add(km)
                node_support_paths[km].add(pname)
            for a, b in zip(kpath, kpath[1:]):
                edge = (a, b)
                edge_support[edge] += 1
                edge_support_paths[edge].add(pname)

    node_list = sorted(nodes)
    node_id = {node: i for i, node in enumerate(node_list)}

    edge_list = sorted(edge_support, key=lambda e: (-len(edge_support_paths[e]), e[0], e[1]))
    edge_id = {edge: i for i, edge in enumerate(edge_list)}

    for pname, kpath in raw_paths.items():
        path_node_ids[pname] = [node_id[km] for km in kpath]
        path_edge_ids[pname] = [edge_id[(a, b)] for a, b in zip(kpath, kpath[1:]) if (a, b) in edge_id]

    nodes_json = []
    for node in node_list:
        nodes_json.append(
            {
                "id": node_id[node],
                "label": node,
                "support": len(node_support_paths[node]),
            }
        )

    edges_json = []
    for edge in edge_list:
        a, b = edge
        edges_json.append(
            {
                "id": edge_id[edge],
                "source": node_id[a],
                "target": node_id[b],
                "supportPaths": len(edge_support_paths[edge]),
                "supportTraversals": edge_support[edge],
                "label": b[-1],
            }
        )

    return {
        "k": k,
        "nodes": nodes_json,
        "edges": edges_json,
        "paths": path_edge_ids,
        "pathNodes": path_node_ids,
        "pathMeta": path_meta,
    }


def circle_layout(nodes: list[dict], width: int, height: int):
    cx, cy = width / 2, height / 2
    radius = min(width, height) * 0.42
    ordered = sorted(nodes, key=lambda n: n["label"])
    positions = {}
    for i, node in enumerate(ordered):
        angle = -math.pi / 2 + 2 * math.pi * i / max(1, len(ordered))
        positions[node["id"]] = {
            "x": cx + radius * math.cos(angle),
            "y": cy + radius * math.sin(angle),
        }
    return positions


def write_tables(graph: dict, out_dir: Path, prefix: str):
    nodes_path = out_dir / f"{prefix}.nodes.tsv"
    edges_path = out_dir / f"{prefix}.edges.tsv"
    paths_path = out_dir / f"{prefix}.paths.tsv"

    with nodes_path.open("w", encoding="utf-8") as w:
        w.write("node_id\tkmer\tsupport_paths\n")
        for n in graph["nodes"]:
            w.write(f"{n['id']}\t{n['label']}\t{n['support']}\n")

    with edges_path.open("w", encoding="utf-8") as w:
        w.write("edge_id\tfrom_node\tto_node\tfrom_kmer\tto_kmer\tbase\tsupport_paths\tsupport_traversals\n")
        node_label = {n["id"]: n["label"] for n in graph["nodes"]}
        for e in graph["edges"]:
            w.write(
                f"{e['id']}\t{e['source']}\t{e['target']}\t{node_label[e['source']]}\t"
                f"{node_label[e['target']]}\t{e['label']}\t{e['supportPaths']}\t{e['supportTraversals']}\n"
            )

    with paths_path.open("w", encoding="utf-8") as w:
        w.write("path_name\tsequence_length\tkmer_count\tedge_steps\tedge_path\n")
        for pname in sorted(graph["paths"]):
            meta = graph["pathMeta"][pname]
            edges = ",".join(str(x) for x in graph["paths"][pname])
            w.write(f"{pname}\t{meta['length']}\t{meta['kmers']}\t{len(graph['paths'][pname])}\t{edges}\n")

    return nodes_path, edges_path, paths_path


def write_html(graph: dict, out_path: Path, title: str):
    width, height = 1320, 1080
    graph["positions"] = circle_layout(graph["nodes"], width, height)
    graph_json = json.dumps(graph, ensure_ascii=False, separators=(",", ":"))
    escaped_title = html.escape(title)

    html_text = f"""<!doctype html>
<html>
<head>
  <meta charset="utf-8">
  <title>{escaped_title}</title>
  <style>
    body {{ margin: 0; font-family: Arial, sans-serif; color: #1f2937; background: #f8fafc; }}
    header {{ padding: 14px 18px; background: white; border-bottom: 1px solid #d1d5db; position: sticky; top: 0; z-index: 3; }}
    h1 {{ font-size: 18px; margin: 0 0 10px; }}
    .controls {{ display: flex; gap: 12px; align-items: center; flex-wrap: wrap; }}
    select, input {{ height: 30px; font-size: 13px; }}
    button {{ height: 30px; border: 1px solid #9ca3af; background: white; border-radius: 4px; cursor: pointer; }}
    main {{ display: grid; grid-template-columns: minmax(760px, 1fr) 360px; gap: 12px; padding: 12px; }}
    svg {{ width: 100%; height: calc(100vh - 105px); background: #fbfbf8; border: 1px solid #d1d5db; }}
    line.edge {{ stroke: #9ca3af; opacity: .28; }}
    line.edge.active {{ stroke: #dc2626; opacity: .95; }}
    circle.node {{ stroke: white; stroke-width: 1.2; }}
    circle.node.active {{ stroke: #111827; stroke-width: 3; }}
    text.label {{ font-size: 10px; fill: white; text-anchor: middle; pointer-events: none; font-weight: 700; }}
    aside {{ background: white; border: 1px solid #d1d5db; padding: 12px; overflow: auto; height: calc(100vh - 130px); }}
    .stat {{ display: inline-block; margin: 2px 4px 2px 0; padding: 2px 7px; border-radius: 12px; background: #eef2ff; font-size: 12px; }}
    code {{ font-family: Consolas, monospace; font-size: 12px; word-break: break-all; }}
    table {{ border-collapse: collapse; width: 100%; font-size: 12px; }}
    td, th {{ border-bottom: 1px solid #e5e7eb; text-align: left; padding: 4px; }}
  </style>
</head>
<body>
<header>
  <h1>{escaped_title}</h1>
  <div class="controls">
    <label>选择路径 <select id="pathSelect"></select></label>
    <label>搜索 <input id="search" placeholder="sample or k-mer"></label>
    <button id="clearBtn">清除高亮</button>
    <span id="summary"></span>
  </div>
</header>
<main>
  <svg id="svg" viewBox="0 0 {width} {height}">
    <defs><marker id="arrow" markerWidth="8" markerHeight="8" refX="8" refY="3" orient="auto" markerUnits="strokeWidth"><path d="M0,0 L0,6 L8,3 z" fill="#9ca3af"/></marker></defs>
    <g id="edges"></g>
    <g id="nodes"></g>
  </svg>
  <aside>
    <h3>说明</h3>
    <p>每条 FASTA 记录是一条 path；相同 k-mer 合并成同一个节点，相同 k-mer 转移合并成同一条边。</p>
    <p>节点越大表示经过该 k-mer 的路径越多；边越粗表示支持路径越多。选择路径后会高亮该序列经过的边和节点。</p>
    <div id="details"></div>
  </aside>
</main>
<script>
const GRAPH = {graph_json};
const nodeById = new Map(GRAPH.nodes.map(n => [n.id, n]));
const edgeById = new Map(GRAPH.edges.map(e => [e.id, e]));
const svgEdges = document.getElementById('edges');
const svgNodes = document.getElementById('nodes');
const details = document.getElementById('details');
const maxNodeSupport = Math.max(...GRAPH.nodes.map(n => n.support));
const maxEdgeSupport = Math.max(...GRAPH.edges.map(e => e.supportPaths));

document.getElementById('summary').innerHTML =
  `<span class="stat">k: ${{GRAPH.k}}</span><span class="stat">nodes: ${{GRAPH.nodes.length}}</span><span class="stat">edges: ${{GRAPH.edges.length}}</span><span class="stat">paths: ${{Object.keys(GRAPH.paths).length}}</span>`;

function colorForNode(n) {{
  if (n.support === maxNodeSupport) return '#2563eb';
  if (n.support >= maxNodeSupport * 0.25) return '#d9480f';
  return '#7c3aed';
}}

function draw() {{
  for (const e of GRAPH.edges) {{
    const a = GRAPH.positions[e.source], b = GRAPH.positions[e.target];
    const dx = b.x - a.x, dy = b.y - a.y;
    const dist = Math.hypot(dx, dy) || 1;
    const x1 = a.x + dx / dist * 15, y1 = a.y + dy / dist * 15;
    const x2 = b.x - dx / dist * 15, y2 = b.y - dy / dist * 15;
    const line = document.createElementNS('http://www.w3.org/2000/svg', 'line');
    line.setAttribute('x1', x1); line.setAttribute('y1', y1);
    line.setAttribute('x2', x2); line.setAttribute('y2', y2);
    line.setAttribute('marker-end', 'url(#arrow)');
    line.setAttribute('class', 'edge');
    line.setAttribute('data-edge', e.id);
    line.style.strokeWidth = String(0.6 + 5 * e.supportPaths / maxEdgeSupport);
    line.innerHTML = `<title>${{nodeById.get(e.source).label}} -> ${{nodeById.get(e.target).label}}\\nsupport paths: ${{e.supportPaths}}\\ntraversals: ${{e.supportTraversals}}</title>`;
    svgEdges.appendChild(line);
  }}
  for (const n of GRAPH.nodes) {{
    const p = GRAPH.positions[n.id];
    const g = document.createElementNS('http://www.w3.org/2000/svg', 'g');
    const c = document.createElementNS('http://www.w3.org/2000/svg', 'circle');
    c.setAttribute('cx', p.x); c.setAttribute('cy', p.y);
    c.setAttribute('r', 7 + 14 * n.support / maxNodeSupport);
    c.setAttribute('fill', colorForNode(n));
    c.setAttribute('class', 'node');
    c.setAttribute('data-node', n.id);
    c.innerHTML = `<title>${{n.label}}\\nsupport paths: ${{n.support}}</title>`;
    const t = document.createElementNS('http://www.w3.org/2000/svg', 'text');
    t.setAttribute('x', p.x); t.setAttribute('y', p.y + 4);
    t.setAttribute('class', 'label');
    t.textContent = n.label;
    g.appendChild(c); g.appendChild(t); svgNodes.appendChild(g);
  }}
}}

function fillSelect() {{
  const sel = document.getElementById('pathSelect');
  sel.innerHTML = '<option value="">全部路径叠加</option>';
  for (const name of Object.keys(GRAPH.paths).sort()) {{
    const opt = document.createElement('option');
    opt.value = name; opt.textContent = name;
    sel.appendChild(opt);
  }}
}}

function clearHighlight() {{
  document.querySelectorAll('.edge.active').forEach(x => x.classList.remove('active'));
  document.querySelectorAll('.node.active').forEach(x => x.classList.remove('active'));
  details.innerHTML = '<p>当前显示全部路径叠加。</p>';
}}

function highlightPath(name) {{
  clearHighlight();
  if (!name) return;
  const edgeIds = GRAPH.paths[name] || [];
  const nodeIds = new Set(GRAPH.pathNodes[name] || []);
  for (const id of edgeIds) {{
    const el = document.querySelector(`[data-edge="${{id}}"]`);
    if (el) el.classList.add('active');
  }}
  for (const id of nodeIds) {{
    const el = document.querySelector(`[data-node="${{id}}"]`);
    if (el) el.classList.add('active');
  }}
  const meta = GRAPH.pathMeta[name];
  details.innerHTML = `<h3>${{name}}</h3><table>
    <tr><th>length</th><td>${{meta.length}}</td></tr>
    <tr><th>k-mers</th><td>${{meta.kmers}}</td></tr>
    <tr><th>edge steps</th><td>${{edgeIds.length}}</td></tr>
    <tr><th>file</th><td><code>${{meta.file}}</code></td></tr>
    <tr><th>header</th><td><code>${{meta.header}}</code></td></tr>
  </table>`;
}}

function searchTerm(term) {{
  clearHighlight();
  if (!term) return;
  const q = term.toUpperCase();
  const pathNames = Object.keys(GRAPH.paths).filter(p => p.toUpperCase().includes(q));
  if (pathNames.length === 1) {{
    document.getElementById('pathSelect').value = pathNames[0];
    highlightPath(pathNames[0]);
    return;
  }}
  const matchingNodes = GRAPH.nodes.filter(n => n.label.includes(q));
  for (const n of matchingNodes) {{
    const el = document.querySelector(`[data-node="${{n.id}}"]`);
    if (el) el.classList.add('active');
  }}
  details.innerHTML = `<h3>搜索结果</h3><p>paths: ${{pathNames.length}}, k-mer nodes: ${{matchingNodes.length}}</p>`;
}}

draw();
fillSelect();
clearHighlight();
document.getElementById('pathSelect').addEventListener('change', e => highlightPath(e.target.value));
document.getElementById('clearBtn').addEventListener('click', () => {{
  document.getElementById('pathSelect').value = '';
  document.getElementById('search').value = '';
  clearHighlight();
}});
document.getElementById('search').addEventListener('change', e => searchTerm(e.target.value));
</script>
</body>
</html>"""

    out_path.write_text(html_text, encoding="utf-8")


def main():
    parser = argparse.ArgumentParser(description="Build a path-aware de Bruijn graph HTML viewer.")
    parser.add_argument("inputs", nargs="+", type=Path, help="FASTA files or directories")
    parser.add_argument("-k", type=int, default=3, help="k-mer size")
    parser.add_argument("-o", "--out-dir", type=Path, default=Path("path_overlay_graph_out"))
    parser.add_argument("--prefix", default="path_overlay_graph")
    parser.add_argument("--recursive", action="store_true", help="recursively search FASTA files in directories")
    args = parser.parse_args()

    files = iter_fasta_files(args.inputs, args.recursive)
    if not files:
        raise SystemExit("No FASTA files found.")
    args.out_dir.mkdir(parents=True, exist_ok=True)

    graph = build_graph(files, args.k)
    nodes_path, edges_path, paths_path = write_tables(graph, args.out_dir, args.prefix)
    html_path = args.out_dir / f"{args.prefix}.html"
    write_html(graph, html_path, f"{args.prefix}: path-aware de Bruijn graph")

    summary_path = args.out_dir / f"{args.prefix}.summary.txt"
    with summary_path.open("w", encoding="utf-8") as w:
        w.write(f"input_files\t{len(files)}\n")
        w.write(f"k\t{args.k}\n")
        w.write(f"paths\t{len(graph['paths'])}\n")
        w.write(f"nodes\t{len(graph['nodes'])}\n")
        w.write(f"edges\t{len(graph['edges'])}\n")

    print(html_path)
    print(nodes_path)
    print(edges_path)
    print(paths_path)
    print(summary_path)


if __name__ == "__main__":
    main()
