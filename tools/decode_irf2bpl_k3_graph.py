from pathlib import Path
from collections import Counter
import html
import math


INPUT_BASE = Path(r"C:\Users\Think\Desktop\IRF2BPL")
OUT_BASE = Path(r"E:\基因组\项目\dank\IRF2BPL_k3_decoded")
K = 3
ALPHABET = "ACGT"
MASK = (1 << (2 * (K - 1))) - 1


def decode(num, k=K):
    chars = ["A"] * k
    for i in range(k - 1, -1, -1):
        chars[i] = ALPHABET[num & 3]
        num >>= 2
    return "".join(chars)


def read_rows(path):
    locus = None
    rows = []
    with path.open() as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                locus = line[1:]
                continue
            parts = line.split("\t")
            val = int(parts[1]) if len(parts) > 1 else None
            rows.append((locus, int(parts[0]), val))
    return rows


def write_readable(kind, path):
    out = OUT_BASE / f"IRF2BPL_APG_k3.{kind}.readable.tsv"
    rows = read_rows(path)
    with out.open("w", newline="") as w:
        if kind == "graph":
            w.write("locus\tkmer_id\tkmer_seq\tedge_mask\tnext_bases\tout_degree\n")
            for locus, num, edge in rows:
                next_bases = "".join(ALPHABET[i] for i in range(4) if edge & (1 << i))
                w.write(f"{locus}\t{num}\t{decode(num)}\t{edge}\t{next_bases}\t{len(next_bases)}\n")
        else:
            w.write("locus\tkmer_id\tkmer_seq\tcount\n")
            for locus, num, count in rows:
                w.write(f"{locus}\t{num}\t{decode(num)}\t{count}\n")
    return out


def main():
    OUT_BASE.mkdir(parents=True, exist_ok=True)
    files = {
        "tr": INPUT_BASE / "IRF2BPL_APG_k3.tr.kmers",
        "fl": INPUT_BASE / "IRF2BPL_APG_k3.fl.kmers",
        "graph": INPUT_BASE / "IRF2BPL_APG_k3.graph.kmers",
    }
    outputs = [write_readable(kind, path) for kind, path in files.items()]

    graph_rows = read_rows(files["graph"])
    nodes = {num: {"seq": decode(num), "mask": edge} for _, num, edge in graph_rows}
    edges = []
    indeg = Counter()
    outdeg = Counter()
    self_loops = []
    for _, num, edge in graph_rows:
        for i, base in enumerate(ALPHABET):
            if edge & (1 << i):
                dst = ((num & MASK) << 2) + i
                if dst in nodes:
                    edges.append((num, dst, base))
                    outdeg[num] += 1
                    indeg[dst] += 1
                    if dst == num:
                        self_loops.append((num, base))

    width, height = 1180, 1180
    cx, cy = width / 2, height / 2
    radius = 470
    ordered = sorted(nodes, key=lambda n: nodes[n]["seq"])
    pos = {}
    for i, n in enumerate(ordered):
        angle = -math.pi / 2 + 2 * math.pi * i / len(ordered)
        pos[n] = (cx + radius * math.cos(angle), cy + radius * math.sin(angle))

    edge_svg = []
    for s, d, label in edges:
        x1, y1 = pos[s]
        x2, y2 = pos[d]
        if s == d:
            edge_svg.append(
                f'<path d="M{x1:.1f},{y1-15:.1f} C{x1+45:.1f},{y1-70:.1f} {x1-45:.1f},{y1-70:.1f} {x1:.1f},{y1-15:.1f}" '
                f'class="loop" marker-end="url(#arrow)"><title>{nodes[s]["seq"]} + {label}</title></path>'
            )
        else:
            dx, dy = x2 - x1, y2 - y1
            dist = math.sqrt(dx * dx + dy * dy) or 1
            x1p, y1p = x1 + dx / dist * 18, y1 + dy / dist * 18
            x2p, y2p = x2 - dx / dist * 18, y2 - dy / dist * 18
            edge_svg.append(
                f'<line x1="{x1p:.1f}" y1="{y1p:.1f}" x2="{x2p:.1f}" y2="{y2p:.1f}" marker-end="url(#arrow)">'
                f"<title>{nodes[s]['seq']} -> {nodes[d]['seq']} via {label}</title></line>"
            )

    node_svg = []
    for n in ordered:
        x, y = pos[n]
        degree = indeg[n] + outdeg[n]
        color = "#d9480f" if outdeg[n] == 4 else "#2563eb"
        node_svg.append(
            f'<g><circle cx="{x:.1f}" cy="{y:.1f}" r="{12 + min(6, degree):.1f}" fill="{color}">'
            f"<title>id: {n}\\nseq: {nodes[n]['seq']}\\nin: {indeg[n]} out: {outdeg[n]} mask: {nodes[n]['mask']}</title></circle>"
            f'<text class="node-label" x="{x:.1f}" y="{y+4:.1f}">{nodes[n]["seq"]}</text></g>'
        )

    summary = {
        "nodes": len(nodes),
        "edges": len(edges),
        "self_loops": len(self_loops),
        "nodes_with_4_out_edges": sum(1 for n in nodes if outdeg[n] == 4),
    }
    badges = " ".join(f'<span class="badge">{k}: {v}</span>' for k, v in summary.items())
    html_text = f"""<!doctype html>
<html><head><meta charset="utf-8"><title>IRF2BPL APG k=3 full graph</title>
<style>
body {{ font-family: Arial, sans-serif; margin: 24px; color: #1f2937; }}
.wrap {{ max-width: 1240px; }}
svg {{ width: 100%; height: auto; border: 1px solid #d1d5db; background: #fbfbf8; }}
line, path {{ stroke: #9ca3af; stroke-width: 1; opacity: .32; fill: none; }}
.loop {{ stroke: #7c3aed; opacity: .55; }}
.node-label {{ font-size: 10px; fill: white; text-anchor: middle; pointer-events: none; font-weight: 700; }}
.badge {{ display: inline-block; padding: 2px 8px; margin-right: 8px; border-radius: 12px; background: #eef2ff; }}
</style></head><body><div class="wrap">
<h1>IRF2BPL_APG k=3 full de Bruijn graph</h1>
<p>{badges}</p>
<p>All 64 possible 3-mers are present. Orange nodes have all four outgoing bases; purple arcs are self-loops. Hover nodes or edges for details.</p>
<svg viewBox="0 0 {width} {height}" role="img" aria-label="IRF2BPL APG k=3 full graph">
<defs><marker id="arrow" markerWidth="8" markerHeight="8" refX="8" refY="3" orient="auto" markerUnits="strokeWidth"><path d="M0,0 L0,6 L8,3 z" fill="#9ca3af" /></marker></defs>
<g>{''.join(edge_svg)}</g>
<g>{''.join(node_svg)}</g>
</svg>
</div></body></html>"""

    html_out = OUT_BASE / "IRF2BPL_APG_k3.full_graph.html"
    html_out.write_text(html_text, encoding="utf-8")
    outputs.append(html_out)

    dot_out = OUT_BASE / "IRF2BPL_APG_k3.full_graph.dot"
    with dot_out.open("w") as w:
        w.write("digraph IRF2BPL_APG_k3 {\n")
        for n in ordered:
            w.write(f'  "{nodes[n]["seq"]}";\n')
        for s, d, label in edges:
            w.write(f'  "{nodes[s]["seq"]}" -> "{nodes[d]["seq"]}" [label="{label}"];\n')
        w.write("}\n")
    outputs.append(dot_out)

    summary_out = OUT_BASE / "IRF2BPL_APG_k3.graph_summary.txt"
    with summary_out.open("w") as w:
        for key, value in summary.items():
            w.write(f"{key}\t{value}\n")
        w.write("out_degree_distribution\t" + repr(sorted(Counter(outdeg.values()).items())) + "\n")
        w.write("edge_mask_distribution\t" + repr(sorted(Counter(v["mask"] for v in nodes.values()).items())) + "\n")
        w.write("self_loops\t" + ",".join(f"{nodes[n]['seq']}+{b}" for n, b in self_loops) + "\n")
    outputs.append(summary_out)

    for out in outputs:
        print(out)


if __name__ == "__main__":
    main()
