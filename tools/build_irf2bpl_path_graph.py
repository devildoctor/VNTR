from pathlib import Path
from collections import defaultdict, Counter
import html
import math


INPUT_DIR = Path(r"C:\Users\Think\Desktop\IRF2BPL\sample_seqs\APG")
OUT_DIR = Path(r"E:\基因组\项目\dank\IRF2BPL_path_graph_k3")
K = 3


def read_fasta(path):
    name = None
    seqs = []
    buf = []
    for line in path.read_text().splitlines():
        line = line.strip()
        if not line:
            continue
        if line.startswith(">"):
            if name is not None:
                seqs.append((name, "".join(buf).upper()))
            name = line[1:].strip()
            buf = []
        else:
            buf.append(line)
    if name is not None:
        seqs.append((name, "".join(buf).upper()))
    if len(seqs) != 1:
        raise ValueError(f"{path} has {len(seqs)} records; expected 1")
    return seqs[0]


def kmers(seq, k):
    return [seq[i : i + k] for i in range(0, len(seq) - k + 1) if "N" not in seq[i : i + k]]


def compress_graph(nodes, succ, pred):
    unitigs = []
    node_to_unitig = {}
    used_edges = set()

    def add_unitig(path):
        uid = f"u{len(unitigs):04d}"
        seq = path[0] + "".join(km[-1] for km in path[1:])
        for km in path:
            node_to_unitig[km] = uid
        unitigs.append({"id": uid, "kmers": path, "seq": seq})
        return uid

    starts = [n for n in nodes if len(pred[n]) != 1 or len(succ[n]) != 1]
    for start in sorted(starts):
        for nxt in sorted(succ[start]):
            edge = (start, nxt)
            if edge in used_edges:
                continue
            used_edges.add(edge)
            path = [start, nxt]
            cur = nxt
            while len(pred[cur]) == 1 and len(succ[cur]) == 1:
                nxt2 = next(iter(succ[cur]))
                edge2 = (cur, nxt2)
                if edge2 in used_edges:
                    break
                used_edges.add(edge2)
                path.append(nxt2)
                cur = nxt2
                if cur == start:
                    break
            add_unitig(path)

    # Handle isolated linear singleton nodes and pure cycles.
    assigned = set(node_to_unitig)
    for node in sorted(nodes):
        if node in assigned:
            continue
        if len(succ[node]) == 0:
            add_unitig([node])
            assigned.add(node)
            continue
        path = [node]
        cur = node
        seen = {node}
        while len(succ[cur]) == 1:
            nxt = next(iter(succ[cur]))
            if nxt in seen:
                break
            path.append(nxt)
            seen.add(nxt)
            cur = nxt
        add_unitig(path)
        assigned.update(path)

    return unitigs, node_to_unitig


def collapse_path(kmer_path, node_to_unitig):
    unitig_path = []
    last = None
    for km in kmer_path:
        uid = node_to_unitig.get(km)
        if uid is None:
            continue
        if uid != last:
            unitig_path.append(uid)
            last = uid
    return unitig_path


def layout_nodes(unitigs, edges):
    # Deterministic layered-ish layout: high-support backbone left to right,
    # lower-support branches around it.
    width, height = 1600, 1000
    ids = [u["id"] for u in unitigs]
    degree = Counter()
    for a, b in edges:
        degree[a] += 1
        degree[b] += 1
    ordered = sorted(ids, key=lambda uid: (-unitig_support[uid], -degree[uid], uid))
    pos = {}
    backbone = ordered[: min(60, len(ordered))]
    for i, uid in enumerate(backbone):
        x = 80 + i * (width - 160) / max(1, len(backbone) - 1)
        y = height * 0.48 + 80 * math.sin(i / 3)
        pos[uid] = [x, y]
    remaining = ordered[len(backbone) :]
    cols = 16
    for i, uid in enumerate(remaining):
        col = i % cols
        row = i // cols
        x = 80 + col * (width - 160) / max(1, cols - 1)
        y = 90 + (row % 7) * 115
        if 360 < y < 620:
            y += 320
        pos[uid] = [x, min(height - 70, y)]
    return pos, width, height


def short_name(path):
    stem = path.stem
    stem = stem.replace(".IRF2BPL.DNA", "")
    return stem


OUT_DIR.mkdir(parents=True, exist_ok=True)
fasta_files = sorted(INPUT_DIR.glob("*.fasta"))
if not fasta_files:
    raise SystemExit(f"No FASTA files found in {INPUT_DIR}")

paths = {}
seq_info = {}
nodes = set()
succ = defaultdict(set)
pred = defaultdict(set)
edge_paths = defaultdict(set)
node_paths = defaultdict(set)

for fasta in fasta_files:
    header, seq = read_fasta(fasta)
    pname = short_name(fasta)
    kpath = kmers(seq, K)
    paths[pname] = kpath
    seq_info[pname] = {"file": str(fasta), "header": header, "length": len(seq), "n_kmers": len(kpath)}
    for km in kpath:
        nodes.add(km)
        node_paths[km].add(pname)
    for a, b in zip(kpath, kpath[1:]):
        succ[a].add(b)
        pred[b].add(a)
        edge_paths[(a, b)].add(pname)

for n in list(nodes):
    succ[n]
    pred[n]

unitigs, node_to_unitig = compress_graph(nodes, succ, pred)
unitig_by_id = {u["id"]: u for u in unitigs}

unitig_support = Counter()
unitig_path_examples = defaultdict(list)
sample_unitig_paths = {}
for pname, kpath in paths.items():
    upath = collapse_path(kpath, node_to_unitig)
    sample_unitig_paths[pname] = upath
    for uid in set(upath):
        unitig_support[uid] += 1
        if len(unitig_path_examples[uid]) < 6:
            unitig_path_examples[uid].append(pname)

unitig_edges = defaultdict(set)
unitig_edge_support = Counter()
for pname, upath in sample_unitig_paths.items():
    for a, b in zip(upath, upath[1:]):
        if a != b:
            unitig_edges[a].add(b)
            unitig_edge_support[(a, b)] += 1

edge_list = sorted(unitig_edge_support)
pos, width, height = layout_nodes(unitigs, edge_list)

nodes_tsv = OUT_DIR / f"IRF2BPL_APG_k{K}_path_unitigs.tsv"
with nodes_tsv.open("w") as w:
    w.write("unitig_id\tlength\tkmer_count\tsupport_paths\tsequence_prefix\tsequence\n")
    for u in sorted(unitigs, key=lambda x: (-unitig_support[x["id"]], x["id"])):
        seq = u["seq"]
        w.write(
            f"{u['id']}\t{len(seq)}\t{len(u['kmers'])}\t{unitig_support[u['id']]}\t{seq[:80]}\t{seq}\n"
        )

edges_tsv = OUT_DIR / f"IRF2BPL_APG_k{K}_path_edges.tsv"
with edges_tsv.open("w") as w:
    w.write("from_unitig\tto_unitig\tsupport_paths\n")
    for a, b in edge_list:
        w.write(f"{a}\t{b}\t{unitig_edge_support[(a, b)]}\n")

paths_tsv = OUT_DIR / f"IRF2BPL_APG_k{K}_sample_paths.tsv"
with paths_tsv.open("w") as w:
    w.write("sample_path\tsequence_length\tkmer_count\tunitig_steps\tunitig_path\n")
    for pname in sorted(sample_unitig_paths):
        upath = sample_unitig_paths[pname]
        w.write(
            f"{pname}\t{seq_info[pname]['length']}\t{seq_info[pname]['n_kmers']}\t{len(upath)}\t{','.join(upath)}\n"
        )

summary = {
    "input_fastas": len(fasta_files),
    "k": K,
    "raw_kmer_nodes": len(nodes),
    "raw_kmer_edges": sum(len(v) for v in succ.values()),
    "compressed_unitigs": len(unitigs),
    "compressed_edges": len(edge_list),
    "max_unitig_support": max(unitig_support.values()) if unitigs else 0,
}
summary_txt = OUT_DIR / f"IRF2BPL_APG_k{K}_path_graph_summary.txt"
with summary_txt.open("w") as w:
    for k, v in summary.items():
        w.write(f"{k}\t{v}\n")

edge_svg = []
for a, b in edge_list:
    x1, y1 = pos[a]
    x2, y2 = pos[b]
    dx, dy = x2 - x1, y2 - y1
    dist = math.sqrt(dx * dx + dy * dy) or 1
    x1p, y1p = x1 + dx / dist * 14, y1 + dy / dist * 14
    x2p, y2p = x2 - dx / dist * 14, y2 - dy / dist * 14
    support = unitig_edge_support[(a, b)]
    stroke = 0.6 + 4.0 * support / len(fasta_files)
    edge_svg.append(
        f'<line x1="{x1p:.1f}" y1="{y1p:.1f}" x2="{x2p:.1f}" y2="{y2p:.1f}" '
        f'style="stroke-width:{stroke:.2f}" marker-end="url(#arrow)">'
        f"<title>{a} -> {b}\\nsupport paths: {support}</title></line>"
    )

node_svg = []
for u in unitigs:
    uid = u["id"]
    x, y = pos[uid]
    support = unitig_support[uid]
    r = 4 + 16 * support / len(fasta_files)
    if support == len(fasta_files):
        color = "#2563eb"
    elif support >= len(fasta_files) * 0.25:
        color = "#d9480f"
    else:
        color = "#7c3aed"
    label = uid if support >= len(fasta_files) * 0.35 or len(u["seq"]) > 80 else ""
    title = (
        f"{uid}\\nlength: {len(u['seq'])}\\nkmer_count: {len(u['kmers'])}\\n"
        f"support paths: {support}\\nexamples: {', '.join(unitig_path_examples[uid])}\\n"
        f"sequence: {u['seq'][:220]}"
    )
    node_svg.append(
        f'<g><circle cx="{x:.1f}" cy="{y:.1f}" r="{r:.1f}" fill="{color}">'
        f"<title>{html.escape(title)}</title></circle>"
        f'<text x="{x:.1f}" y="{y-r-4:.1f}">{label}</text></g>'
    )

badges = " ".join(f'<span class="badge">{k}: {v}</span>' for k, v in summary.items())
html_out = OUT_DIR / f"IRF2BPL_APG_k{K}_path_unitig_graph.html"
html_text = f"""<!doctype html>
<html><head><meta charset="utf-8"><title>IRF2BPL APG path-aware unitig graph</title>
<style>
body {{ font-family: Arial, sans-serif; margin: 24px; color: #1f2937; }}
.wrap {{ max-width: 1660px; }}
svg {{ width: 100%; height: auto; border: 1px solid #d1d5db; background: #fbfbf8; }}
line {{ stroke: #9ca3af; opacity: .42; }}
text {{ font-size: 10px; fill: #111827; text-anchor: middle; paint-order: stroke; stroke: #fbfbf8; stroke-width: 3px; }}
.badge {{ display: inline-block; padding: 2px 8px; margin-right: 8px; border-radius: 12px; background: #eef2ff; }}
.legend span {{ margin-right: 18px; }}
</style></head><body><div class="wrap">
<h1>IRF2BPL APG path-aware de Bruijn graph, k={K}</h1>
<p>{badges}</p>
<p class="legend"><span><b style="color:#2563eb">blue</b>: shared by all paths</span><span><b style="color:#d9480f">orange</b>: common variant segment</span><span><b style="color:#7c3aed">purple</b>: rarer segment</span><span>node/edge size reflects path support; hover for details</span></p>
<svg viewBox="0 0 {width} {height}" role="img" aria-label="IRF2BPL APG path-aware unitig graph">
<defs><marker id="arrow" markerWidth="8" markerHeight="8" refX="8" refY="3" orient="auto" markerUnits="strokeWidth"><path d="M0,0 L0,6 L8,3 z" fill="#9ca3af" /></marker></defs>
<g>{''.join(edge_svg)}</g>
<g>{''.join(node_svg)}</g>
</svg>
<p>Each original FASTA sequence is represented in <code>IRF2BPL_APG_k21_sample_paths.tsv</code> as an ordered list of unitigs. Identical sequence segments are merged into the same unitig.</p>
</div></body></html>"""
html_out.write_text(html_text, encoding="utf-8")

dot_out = OUT_DIR / f"IRF2BPL_APG_k{K}_path_unitig_graph.dot"
with dot_out.open("w") as w:
    w.write("digraph IRF2BPL_APG_path_graph {\n")
    for u in unitigs:
        uid = u["id"]
        label = f"{uid}\\nlen={len(u['seq'])}\\nsupport={unitig_support[uid]}"
        w.write(f'  "{uid}" [label="{label}"];\n')
    for a, b in edge_list:
        w.write(f'  "{a}" -> "{b}" [label="{unitig_edge_support[(a, b)]}"];\n')
    w.write("}\n")

print(nodes_tsv)
print(edges_tsv)
print(paths_tsv)
print(summary_txt)
print(html_out)
print(dot_out)
