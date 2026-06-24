from pathlib import Path
from collections import defaultdict, Counter
import html
import math


INPUT_BASE = Path(r"C:\Users\Think\Desktop\IRF2BPL")
BASE = Path(r"E:\基因组\项目\dank\IRF2BPL_decoded")
K = 21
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
    out = BASE / f"IRF2BPL_APG.{kind}.readable.tsv"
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
    BASE.mkdir(parents=True, exist_ok=True)
    files = {
        "tr": INPUT_BASE / "IRF2BPL_APG.tr.kmers",
        "fl": INPUT_BASE / "IRF2BPL_APG.fl.kmers",
        "graph": INPUT_BASE / "IRF2BPL_APG.graph.kmers",
    }

    outputs = [write_readable(kind, path) for kind, path in files.items()]

    graph_rows = read_rows(files["graph"])
    nodes = {num: {"seq": decode(num), "mask": edge} for _, num, edge in graph_rows}
    edges = []
    indeg = Counter()
    outdeg = Counter()
    for _, num, edge in graph_rows:
        for i, b in enumerate(ALPHABET):
            if edge & (1 << i):
                dst = ((num & MASK) << 2) + i
                if dst in nodes:
                    edges.append((num, dst, b))
                    outdeg[num] += 1
                    indeg[dst] += 1

    adj = defaultdict(list)
    radj = defaultdict(list)
    for s, d, b in edges:
        adj[s].append((d, b))
        radj[d].append((s, b))

    branch_nodes = [n for n in nodes if indeg[n] != 1 or outdeg[n] != 1]
    branch_nodes.sort(key=lambda n: (-(indeg[n] + outdeg[n]), nodes[n]["seq"]))
    selected = set(branch_nodes[:80])
    for n in list(selected):
        for d, _ in adj[n][:4]:
            selected.add(d)
        for s, _ in radj[n][:4]:
            selected.add(s)
    selected = set(list(selected)[:180])
    sub_edges = [(s, d, b) for s, d, b in edges if s in selected and d in selected]

    sel = list(selected)
    width, height = 1400, 950
    cx, cy = width / 2, height / 2
    radius = min(width, height) * 0.39
    pos = {}
    for i, n in enumerate(sel):
        angle = 2 * math.pi * i / max(len(sel), 1)
        pos[n] = [cx + radius * math.cos(angle), cy + radius * math.sin(angle)]

    for _ in range(180):
        disp = {n: [0.0, 0.0] for n in sel}
        for i, n in enumerate(sel):
            x, y = pos[n]
            for m in sel[i + 1 :]:
                x2, y2 = pos[m]
                dx, dy = x - x2, y - y2
                dist2 = dx * dx + dy * dy + 0.01
                force = 4200 / dist2
                dist = math.sqrt(dist2)
                fx, fy = force * dx / dist, force * dy / dist
                disp[n][0] += fx
                disp[n][1] += fy
                disp[m][0] -= fx
                disp[m][1] -= fy
        for s, d, _ in sub_edges:
            x, y = pos[s]
            x2, y2 = pos[d]
            dx, dy = x2 - x, y2 - y
            dist = math.sqrt(dx * dx + dy * dy) + 0.01
            force = 0.018 * (dist - 95)
            fx, fy = force * dx / dist, force * dy / dist
            disp[s][0] += fx
            disp[s][1] += fy
            disp[d][0] -= fx
            disp[d][1] -= fy
        for n in sel:
            pos[n][0] = min(width - 40, max(40, pos[n][0] + max(-8, min(8, disp[n][0]))))
            pos[n][1] = min(height - 40, max(40, pos[n][1] + max(-8, min(8, disp[n][1]))))

    dot = BASE / "IRF2BPL_APG.branch_subgraph.dot"
    with dot.open("w") as w:
        w.write("digraph IRF2BPL_APG {\n  graph [overlap=false, splines=true];\n")
        w.write('  node [shape=circle, width=0.2, label=""];\n')
        for n in sel:
            w.write(f'  "{n}" [tooltip="{nodes[n]["seq"]}"];\n')
        for s, d, b in sub_edges:
            w.write(f'  "{s}" -> "{d}" [label="{b}"];\n')
        w.write("}\n")

    edge_lines = []
    for s, d, b in sub_edges:
        x1, y1 = pos[s]
        x2, y2 = pos[d]
        edge_lines.append(
            f'<line x1="{x1:.1f}" y1="{y1:.1f}" x2="{x2:.1f}" y2="{y2:.1f}" '
            f'marker-end="url(#arrow)"/><text x="{(x1+x2)/2:.1f}" y="{(y1+y2)/2:.1f}">{b}</text>'
        )

    node_circles = []
    for n in sel:
        x, y = pos[n]
        degree = indeg[n] + outdeg[n]
        color = "#d9480f" if indeg[n] != 1 or outdeg[n] != 1 else "#2563eb"
        r = 4 + min(7, degree * 1.4)
        title = f"id: {n}\\nseq: {nodes[n]['seq']}\\nin: {indeg[n]} out: {outdeg[n]} mask: {nodes[n]['mask']}"
        node_circles.append(
            f'<circle cx="{x:.1f}" cy="{y:.1f}" r="{r:.1f}" fill="{color}">'
            f"<title>{html.escape(title)}</title></circle>"
        )

    summary = {
        "all_graph_nodes": len(nodes),
        "all_graph_edges": len(edges),
        "branch_or_terminal_nodes": len(branch_nodes),
        "visualized_nodes": len(sel),
        "visualized_edges": len(sub_edges),
    }
    badges = " ".join(f'<span class="badge">{k}: {v}</span>' for k, v in summary.items())
    html_text = f"""<!doctype html>
<html><head><meta charset="utf-8"><title>IRF2BPL APG k-mer graph</title>
<style>
body {{ font-family: Arial, sans-serif; margin: 24px; color: #1f2937; }}
.wrap {{ max-width: 1480px; }}
svg {{ width: 100%; height: auto; border: 1px solid #d1d5db; background: #fbfbf8; }}
line {{ stroke: #9ca3af; stroke-width: 1.1; opacity: .65; }}
text {{ font-size: 10px; fill: #374151; paint-order: stroke; stroke: #fbfbf8; stroke-width: 3px; }}
.badge {{ display: inline-block; padding: 2px 8px; margin-right: 8px; border-radius: 12px; background: #eef2ff; }}
.legend span {{ margin-right: 18px; }}
</style></head><body><div class="wrap">
<h1>IRF2BPL_APG de Bruijn / k-mer graph</h1>
<p>{badges}</p>
<p class="legend"><span><b style="color:#d9480f">orange</b>: branch or terminal node</span><span><b style="color:#2563eb">blue</b>: linear neighbor</span><span>hover a node to see decoded 21-mer</span></p>
<svg viewBox="0 0 {width} {height}" role="img" aria-label="IRF2BPL APG branch subgraph">
<defs><marker id="arrow" markerWidth="8" markerHeight="8" refX="8" refY="3" orient="auto" markerUnits="strokeWidth"><path d="M0,0 L0,6 L8,3 z" fill="#9ca3af" /></marker></defs>
<g>{''.join(edge_lines)}</g>
<g>{''.join(node_circles)}</g>
</svg>
</div></body></html>"""

    html_out = BASE / "IRF2BPL_APG.branch_subgraph.html"
    html_out.write_text(html_text, encoding="utf-8")

    summary_out = BASE / "IRF2BPL_APG.graph_summary.txt"
    with summary_out.open("w") as w:
        for key, val in summary.items():
            w.write(f"{key}\t{val}\n")
        w.write("out_degree_distribution\t" + repr(sorted(Counter(outdeg.values()).items())) + "\n")
        w.write("edge_mask_distribution\t" + repr(sorted(Counter(v["mask"] for v in nodes.values()).items())) + "\n")

    outputs.extend([html_out, dot, summary_out])
    for out in outputs:
        print(out)


if __name__ == "__main__":
    main()
