#!/usr/bin/env python3
"""
Build a small repeat-aware motif graph from local FASTA sequences.

The graph is intentionally different from a base-level pangenome graph:
nodes are motif choices in aligned repeat columns, and edges are the observed
sample transitions between consecutive motif choices.
"""

from __future__ import annotations

import argparse
import html
import math
import re
from collections import Counter, defaultdict
from dataclasses import dataclass
from pathlib import Path

try:
    from PIL import Image, ImageDraw, ImageFont
except ImportError:  # pragma: no cover - optional preview dependency
    Image = None
    ImageDraw = None
    ImageFont = None


DEFAULT_MOTIFS = [
    "CAG",
    "CAA",
    "GCG",
    "GCC",
    "GCA",
    "GGC",
    "TCG",
    "GCT",
    "AAG",
    "GAA",
    "GAG",
    "TGC",
    "CGC",
    "CTG",
]

COLORS = [
    "#7e8580",
    "#e56ee8",
    "#75ef8a",
    "#ffc474",
    "#7db0ee",
    "#8fe9e8",
    "#df747d",
    "#b9bab3",
    "#cafa82",
    "#d4b6ed",
    "#8f6ed0",
    "#80bd79",
    "#69d1bd",
    "#ff9bb4",
    "#f8d8ae",
    "#78a0b6",
]


@dataclass
class Node:
    node_id: int
    column: int
    token: str
    support: int
    samples: list[str]

    @property
    def name(self) -> str:
        return f"C{self.column:03d}_{clean_name(self.token)}"

    @property
    def sequence(self) -> str:
        if self.token.startswith("RAW:"):
            return self.token[4:]
        return self.token


@dataclass
class Event:
    sample: str
    event_type: str
    start_column: int
    end_column: int
    detail: str
    support: int


def read_fasta(path: Path) -> list[tuple[str, str]]:
    records: list[tuple[str, str]] = []
    name = None
    chunks: list[str] = []
    with path.open("r", encoding="utf-8") as handle:
        for line in handle:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if name is not None:
                    records.append((name, "".join(chunks).upper()))
                name = line[1:].split()[0]
                chunks = []
            else:
                chunks.append(line)
    if name is not None:
        records.append((name, "".join(chunks).upper()))
    return records


def reverse_complement(seq: str) -> str:
    table = str.maketrans("ACGTNacgtn", "TGCANtgcan")
    return seq.translate(table)[::-1].upper()


def read_gfa_paths(path: Path) -> list[tuple[str, str]]:
    segments: dict[str, str] = {}
    records: list[tuple[str, str]] = []
    with path.open("r", encoding="utf-8") as handle:
        for line in handle:
            line = line.rstrip("\n")
            if not line:
                continue
            fields = line.split("\t")
            if fields[0] == "S" and len(fields) >= 3:
                segments[fields[1]] = fields[2].upper()
            elif fields[0] == "P" and len(fields) >= 3:
                chunks: list[str] = []
                for item in fields[2].split(","):
                    if not item:
                        continue
                    orientation = item[-1]
                    segment_id = item[:-1] if orientation in {"+", "-"} else item
                    if segment_id not in segments:
                        raise SystemExit(f"GFA path {fields[1]} uses missing segment {segment_id}")
                    seq = segments[segment_id]
                    chunks.append(reverse_complement(seq) if orientation == "-" else seq)
                records.append((fields[1], "".join(chunks)))
            elif fields[0] == "W" and len(fields) >= 7:
                sample = fields[1]
                haplotype = fields[2]
                name = f"{sample}_{haplotype}" if haplotype != "*" else sample
                walk = fields[6]
                chunks = []
                for orientation, segment_id in re.findall(r"([<>])([^<>]+)", walk):
                    if segment_id not in segments:
                        raise SystemExit(f"GFA walk {name} uses missing segment {segment_id}")
                    seq = segments[segment_id]
                    chunks.append(reverse_complement(seq) if orientation == "<" else seq)
                records.append((name, "".join(chunks)))
    if not records:
        raise SystemExit(f"No P or W paths found in GFA: {path}")
    return records


def write_fasta(path: Path, records: list[tuple[str, str]]) -> None:
    with path.open("w", encoding="utf-8", newline="\n") as out:
        for name, seq in records:
            out.write(f">{name}\n")
            for i in range(0, len(seq), 80):
                out.write(seq[i : i + 80] + "\n")


def clean_name(value: str) -> str:
    value = value.replace("RAW:", "RAW_")
    return re.sub(r"[^A-Za-z0-9_.:-]", "_", value)


def gfa_name(value: str) -> str:
    return clean_name(value).replace(":", "_")


def tokenize(seq: str, motifs: list[str]) -> list[str]:
    motifs = sorted([m.upper() for m in motifs], key=lambda m: (-len(m), m))
    tokens: list[str] = []
    i = 0
    while i < len(seq):
        hit = None
        for motif in motifs:
            if seq.startswith(motif, i):
                hit = motif
                break
        if hit:
            tokens.append(hit)
            i += len(hit)
            continue

        start = i
        i += 1
        while i < len(seq):
            if any(seq.startswith(motif, i) for motif in motifs):
                break
            i += 1
        tokens.append("RAW:" + seq[start:i])
    return tokens


def score(a: str, b: str) -> int:
    if a == b:
        return 3
    if a.startswith("RAW:") or b.startswith("RAW:"):
        return -2
    return -1


def needleman_wunsch(a: list[str], b: list[str]) -> list[tuple[int | None, int | None]]:
    gap = -2
    n = len(a)
    m = len(b)
    dp = [[0] * (m + 1) for _ in range(n + 1)]
    bt = [[""] * (m + 1) for _ in range(n + 1)]
    for i in range(1, n + 1):
        dp[i][0] = dp[i - 1][0] + gap
        bt[i][0] = "U"
    for j in range(1, m + 1):
        dp[0][j] = dp[0][j - 1] + gap
        bt[0][j] = "L"

    for i in range(1, n + 1):
        for j in range(1, m + 1):
            choices = [
                (dp[i - 1][j - 1] + score(a[i - 1], b[j - 1]), "D"),
                (dp[i - 1][j] + gap, "U"),
                (dp[i][j - 1] + gap, "L"),
            ]
            dp[i][j], bt[i][j] = max(choices, key=lambda x: x[0])

    pairs: list[tuple[int | None, int | None]] = []
    i, j = n, m
    while i > 0 or j > 0:
        move = bt[i][j]
        if move == "D":
            pairs.append((i - 1, j - 1))
            i -= 1
            j -= 1
        elif move == "U":
            pairs.append((i - 1, None))
            i -= 1
        else:
            pairs.append((None, j - 1))
            j -= 1
    pairs.reverse()
    return pairs


def consensus(alignment: list[list[str | None]]) -> list[str]:
    result: list[str] = []
    for col in range(len(alignment[0])):
        counts = Counter(row[col] for row in alignment if row[col] is not None)
        result.append(counts.most_common(1)[0][0] if counts else "RAW:N")
    return result


def progressive_align(token_rows: list[list[str]]) -> list[list[str | None]]:
    if not token_rows:
        return []
    alignment: list[list[str | None]] = [list(token_rows[0])]
    for tokens in token_rows[1:]:
        profile = consensus(alignment)
        pairs = needleman_wunsch(profile, tokens)
        next_alignment = [[] for _ in alignment]
        next_row: list[str | None] = []
        for profile_index, token_index in pairs:
            if profile_index is None:
                for row in next_alignment:
                    row.append(None)
            else:
                for old_row, new_row in zip(alignment, next_alignment):
                    new_row.append(old_row[profile_index])
            next_row.append(tokens[token_index] if token_index is not None else None)
        next_alignment.append(next_row)
        alignment = next_alignment
    return alignment


def build_nodes(
    samples: list[str], alignment: list[list[str | None]]
) -> tuple[list[Node], dict[tuple[int, str], int]]:
    nodes: list[Node] = []
    lookup: dict[tuple[int, str], int] = {}
    next_id = 1
    for col in range(len(alignment[0])):
        token_to_samples: dict[str, list[str]] = defaultdict(list)
        for sample, row in zip(samples, alignment):
            token = row[col]
            if token is not None:
                token_to_samples[token].append(sample)
        for token, token_samples in sorted(
            token_to_samples.items(), key=lambda item: (-len(item[1]), item[0])
        ):
            node = Node(
                node_id=next_id,
                column=col + 1,
                token=token,
                support=len(token_samples),
                samples=token_samples,
            )
            nodes.append(node)
            lookup[(col, token)] = next_id
            next_id += 1
    return nodes, lookup


def row_node_path(row: list[str | None], lookup: dict[tuple[int, str], int]) -> list[int]:
    path: list[int] = []
    for col, token in enumerate(row):
        if token is None:
            continue
        path.append(lookup[(col, token)])
    return path


def build_edges(paths: dict[str, list[int]]) -> dict[tuple[int, int], list[str]]:
    edges: dict[tuple[int, int], list[str]] = defaultdict(list)
    for sample, node_path in paths.items():
        for left, right in zip(node_path, node_path[1:]):
            if left != right:
                edges[(left, right)].append(sample)
    return edges


def support_cutoff(value: float, sample_count: int) -> int:
    if value <= 0:
        return 1
    if value < 1:
        return max(1, math.ceil(value * sample_count))
    return int(math.ceil(value))


def filter_graph(
    nodes: list[Node],
    paths: dict[str, list[int]],
    min_alt_support: int,
) -> tuple[list[Node], dict[str, list[int]], dict[tuple[int, int], list[str]]]:
    kept_node_ids = {node.node_id for node in nodes if node.support >= min_alt_support}
    kept_nodes = [node for node in nodes if node.node_id in kept_node_ids]
    kept_paths = {
        sample: [node_id for node_id in node_path if node_id in kept_node_ids]
        for sample, node_path in paths.items()
    }
    kept_edges = {
        edge: edge_samples
        for edge, edge_samples in build_edges(kept_paths).items()
        if len(edge_samples) >= min_alt_support
    }
    return kept_nodes, kept_paths, kept_edges


def detect_repeat_events(
    nodes: list[Node],
    raw_edges: dict[tuple[int, int], list[str]],
    min_alt_support: int,
    min_core_support: int,
    max_gap_bridge: int,
) -> list[Event]:
    node_by_id = {node.node_id: node for node in nodes}
    events: list[Event] = []

    for node in nodes:
        if node.support < min_alt_support:
            event_type = "singleton_node" if node.support == 1 else "low_support_node"
            for sample in node.samples:
                events.append(
                    Event(
                        sample=sample,
                        event_type=event_type,
                        start_column=node.column,
                        end_column=node.column,
                        detail=f"{node.name}:{node.token}",
                        support=node.support,
                    )
                )
        elif node.support < min_core_support:
            for sample in node.samples:
                events.append(
                    Event(
                        sample=sample,
                        event_type="alt_node",
                        start_column=node.column,
                        end_column=node.column,
                        detail=f"{node.name}:{node.token}",
                        support=node.support,
                    )
                )

        if node.token.startswith("RAW:"):
            for sample in node.samples:
                events.append(
                    Event(
                        sample=sample,
                        event_type="raw_insertion",
                        start_column=node.column,
                        end_column=node.column,
                        detail=f"{node.name}:{node.sequence}",
                        support=node.support,
                    )
                )

    for (left, right), edge_samples in raw_edges.items():
        left_node = node_by_id[left]
        right_node = node_by_id[right]
        column_span = right_node.column - left_node.column
        if len(edge_samples) < min_alt_support:
            event_type = "singleton_edge" if len(edge_samples) == 1 else "low_support_edge"
            for sample in edge_samples:
                events.append(
                    Event(
                        sample=sample,
                        event_type=event_type,
                        start_column=left_node.column,
                        end_column=right_node.column,
                        detail=f"{left_node.name}->{right_node.name}",
                        support=len(edge_samples),
                    )
                )
        if column_span > max_gap_bridge + 1:
            for sample in edge_samples:
                events.append(
                    Event(
                        sample=sample,
                        event_type="long_gap_bridge",
                        start_column=left_node.column,
                        end_column=right_node.column,
                        detail=f"{left_node.name}->{right_node.name}; skipped_columns={column_span - 1}",
                        support=len(edge_samples),
                    )
                )
        elif column_span > 1:
            for sample in edge_samples:
                events.append(
                    Event(
                        sample=sample,
                        event_type="gap_bridge",
                        start_column=left_node.column,
                        end_column=right_node.column,
                        detail=f"{left_node.name}->{right_node.name}; skipped_columns={column_span - 1}",
                        support=len(edge_samples),
                    )
                )

    events.sort(key=lambda event: (event.sample, event.start_column, event.event_type, event.detail))
    return events


def write_gfa(
    out_path: Path,
    nodes: list[Node],
    edges: dict[tuple[int, int], list[str]],
    paths: dict[str, list[int]],
) -> None:
    with out_path.open("w", encoding="utf-8", newline="\n") as out:
        out.write("H\tVN:Z:1.0\tTS:Z:repeat-aware-motif-column-graph\n")
        for node in nodes:
            node_type = "RAW" if node.token.startswith("RAW:") else "MOTIF"
            sample_text = ",".join(node.samples)
            out.write(
                f"S\t{node.node_id}\t{node.sequence}\t"
                f"SN:Z:{node.name}\tMT:Z:{node.token}\t"
                f"CL:i:{node.column}\tSC:i:{node.support}\t"
                f"TP:Z:{node_type}\tSM:Z:{sample_text}\n"
            )
        for (left, right), edge_samples in sorted(edges.items()):
            out.write(
                f"L\t{left}\t+\t{right}\t+\t0M\t"
                f"SC:i:{len(edge_samples)}\tSM:Z:{','.join(edge_samples)}\n"
            )
        for sample, node_path in paths.items():
            walk = ",".join(f"{node_id}+" for node_id in node_path)
            out.write(f"P\t{gfa_name(sample)}\t{walk}\t*\n")


def write_tables(
    out_dir: Path,
    nodes: list[Node],
    edges: dict[tuple[int, int], list[str]],
    paths: dict[str, list[int]],
    samples: list[str],
    alignment: list[list[str | None]],
) -> None:
    node_by_id = {node.node_id: node for node in nodes}
    with (out_dir / "repeat_aware_nodes.tsv").open("w", encoding="utf-8", newline="\n") as out:
        out.write("node_id\tnode_name\tcolumn\ttoken\tsequence\tsupport\tsamples\n")
        for node in nodes:
            out.write(
                f"{node.node_id}\t{node.name}\t{node.column}\t{node.token}\t"
                f"{node.sequence}\t{node.support}\t{','.join(node.samples)}\n"
            )
    with (out_dir / "repeat_aware_edges.tsv").open("w", encoding="utf-8", newline="\n") as out:
        out.write("from_id\tfrom_name\tto_id\tto_name\tsupport\tsamples\n")
        for (left, right), edge_samples in sorted(edges.items()):
            out.write(
                f"{left}\t{node_by_id[left].name}\t{right}\t{node_by_id[right].name}\t"
                f"{len(edge_samples)}\t{','.join(edge_samples)}\n"
            )
    with (out_dir / "repeat_aware_paths.tsv").open("w", encoding="utf-8", newline="\n") as out:
        out.write("sample\tnode_count\tnode_ids\ttokens\n")
        for sample, node_path in paths.items():
            tokens = [node_by_id[node_id].token for node_id in node_path]
            out.write(
                f"{sample}\t{len(node_path)}\t"
                f"{','.join(map(str, node_path))}\t{','.join(tokens)}\n"
            )
    with (out_dir / "repeat_aware_alignment.tsv").open("w", encoding="utf-8", newline="\n") as out:
        out.write("sample\t" + "\t".join(f"C{i + 1:03d}" for i in range(len(alignment[0]))) + "\n")
        for sample, row in zip(samples, alignment):
            values = [token if token is not None else "-" for token in row]
            out.write(sample + "\t" + "\t".join(values) + "\n")


def write_events(out_dir: Path, events: list[Event]) -> None:
    with (out_dir / "repeat_aware_events.tsv").open("w", encoding="utf-8", newline="\n") as out:
        out.write("sample\tevent_type\tstart_column\tend_column\tdetail\tsupport\n")
        for event in events:
            out.write(
                f"{event.sample}\t{event.event_type}\t{event.start_column}\t"
                f"{event.end_column}\t{event.detail}\t{event.support}\n"
            )


def write_parameters(
    out_dir: Path,
    min_core_support: int,
    min_alt_support: int,
    singleton_mode: str,
    max_gap_bridge: int,
    insertion_mode: str,
    alternation_mode: str,
) -> None:
    with (out_dir / "repeat_aware_parameters.tsv").open("w", encoding="utf-8", newline="\n") as out:
        out.write("parameter\tvalue\n")
        out.write(f"min_core_support\t{min_core_support}\n")
        out.write(f"min_alt_support\t{min_alt_support}\n")
        out.write(f"singleton_mode\t{singleton_mode}\n")
        out.write(f"max_gap_bridge\t{max_gap_bridge}\n")
        out.write(f"insertion_mode\t{insertion_mode}\n")
        out.write(f"alternation_mode\t{alternation_mode}\n")


def token_color_map(nodes: list[Node]) -> dict[str, str]:
    counts = Counter(node.token for node in nodes for _ in range(node.support))
    ordered = [token for token, _ in counts.most_common()]
    return {token: COLORS[i % len(COLORS)] for i, token in enumerate(ordered)}


def write_svg(
    out_path: Path,
    nodes: list[Node],
    edges: dict[tuple[int, int], list[str]],
    paths: dict[str, list[int]],
    region_label: str,
) -> None:
    if not nodes:
        out_path.write_text(
            '<svg xmlns="http://www.w3.org/2000/svg" width="900" height="180">'
            '<rect width="900" height="180" fill="#fbfbf8"/>'
            '<text x="28" y="48" font-family="Arial" font-size="22" fill="#18201c">'
            'No nodes passed the current repeat-aware filters</text></svg>',
            encoding="utf-8",
        )
        return
    node_by_id = {node.node_id: node for node in nodes}
    colors = token_color_map(nodes)
    token_counts = Counter(node.token for node in nodes for _ in range(node.support))
    lanes = {token: i for i, (token, _) in enumerate(token_counts.most_common())}
    col_count = max(node.column for node in nodes)
    lane_count = len(lanes)
    left_pad = 120
    top_pad = 140
    x_step = 74
    y_step = 52
    node_w = 58
    node_h = 30
    width = left_pad + col_count * x_step + 180
    height = top_pad + max(1, lane_count) * y_step + 110

    def cx(node: Node) -> float:
        return left_pad + (node.column - 1) * x_step

    def cy(node: Node) -> float:
        return top_pad + lanes[node.token] * y_step

    max_edge = max((len(v) for v in edges.values()), default=1)

    parts = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" '
        f'viewBox="0 0 {width} {height}">',
        "<style>",
        "text{font-family:Arial,Helvetica,sans-serif;fill:#18201c}",
        ".small{font-size:12px}.label{font-size:13px;font-weight:700}.title{font-size:22px;font-weight:700}",
        ".node{stroke:#26332c;stroke-width:1.1}.edge{fill:none;stroke-linecap:round}",
        "</style>",
        f'<rect x="0" y="0" width="{width}" height="{height}" fill="#fbfbf8"/>',
        f'<text x="28" y="38" class="title">IRF2BPL repeat-aware motif graph ({html.escape(region_label)})</text>',
        f'<text x="28" y="62" class="small">node = motif choice in an aligned repeat column; edge width = sample support; paths = {len(paths)}</text>',
    ]

    for col in range(1, col_count + 1):
        x = left_pad + (col - 1) * x_step
        parts.append(f'<line x1="{x}" y1="{top_pad - 28}" x2="{x}" y2="{height - 72}" stroke="#e2e4de"/>')
        parts.append(f'<text x="{x - 7}" y="{top_pad - 42}" class="small">{col}</text>')

    for token, lane in lanes.items():
        y = top_pad + lane * y_step
        label = html.escape(token.replace("RAW:", "RAW "))
        parts.append(f'<text x="28" y="{y + 6}" class="label">{label}</text>')
        parts.append(
            f'<rect x="78" y="{y - 12}" width="22" height="22" rx="4" fill="{colors[token]}" stroke="#44504a"/>'
        )

    for (left, right), sample_list in sorted(edges.items(), key=lambda item: len(item[1])):
        a = node_by_id[left]
        b = node_by_id[right]
        support = len(sample_list)
        stroke = 0.8 + 7.0 * math.sqrt(support / max_edge)
        color = "#59645e" if a.token == b.token else "#bf5b54"
        opacity = 0.18 + 0.55 * support / max_edge
        x1 = cx(a) + node_w / 2
        y1 = cy(a)
        x2 = cx(b) - node_w / 2
        y2 = cy(b)
        mx = (x1 + x2) / 2
        title = html.escape(f"{a.name} -> {b.name}; support={support}; samples={','.join(sample_list[:12])}")
        parts.append(
            f'<path class="edge" d="M{x1:.1f},{y1:.1f} C{mx:.1f},{y1:.1f} {mx:.1f},{y2:.1f} {x2:.1f},{y2:.1f}" '
            f'stroke="{color}" stroke-width="{stroke:.2f}" opacity="{opacity:.2f}"><title>{title}</title></path>'
        )

    for node in sorted(nodes, key=lambda n: (n.support, n.column)):
        x = cx(node) - node_w / 2
        y = cy(node) - node_h / 2
        fill = colors[node.token]
        title = html.escape(f"{node.name}; support={node.support}; samples={','.join(node.samples[:20])}")
        label = html.escape(node.token.replace("RAW:", "R"))
        parts.append(
            f'<g><title>{title}</title><rect class="node" x="{x:.1f}" y="{y:.1f}" '
            f'width="{node_w}" height="{node_h}" rx="5" fill="{fill}"/>'
            f'<text x="{x + 6:.1f}" y="{y + 19:.1f}" class="small">{label}</text>'
            f'<text x="{x + node_w - 18:.1f}" y="{y + 11:.1f}" class="small">{node.support}</text></g>'
        )

    parts.append(f'<text x="28" y="{height - 36}" class="small">Generated by tools/build_repeat_aware_graph.py</text>')
    parts.append("</svg>")
    out_path.write_text("\n".join(parts), encoding="utf-8")


def write_html(svg_path: Path, html_path: Path) -> None:
    svg_text = svg_path.read_text(encoding="utf-8")
    html_path.write_text(
        """<!doctype html>
<html lang="zh-CN">
<head>
  <meta charset="utf-8">
  <title>IRF2BPL repeat-aware motif graph</title>
  <style>
    body { margin: 0; font-family: Arial, Helvetica, sans-serif; background: #f3f4ef; }
    header { padding: 14px 20px; background: #18201c; color: white; }
    main { overflow: auto; padding: 16px; }
    .hint { color: #d9e0d8; font-size: 13px; margin-top: 4px; }
    svg { background: #fbfbf8; box-shadow: 0 1px 12px rgba(0,0,0,.12); }
  </style>
</head>
<body>
  <header>
    <strong>IRF2BPL repeat-aware motif graph</strong>
    <div class="hint">横向是 motif alignment column；同色节点是相同 motif；红色边表示 motif 类型改变；线越粗表示支持样本越多。</div>
  </header>
  <main>
"""
        + svg_text
        + """
  </main>
</body>
</html>
""",
        encoding="utf-8",
    )


def load_font(size: int, bold: bool = False):
    if ImageFont is None:
        return None
    candidates = ["arialbd.ttf" if bold else "arial.ttf", "DejaVuSans-Bold.ttf" if bold else "DejaVuSans.ttf"]
    for candidate in candidates:
        try:
            return ImageFont.truetype(candidate, size)
        except OSError:
            continue
    return ImageFont.load_default()


def write_png(
    out_path: Path,
    nodes: list[Node],
    edges: dict[tuple[int, int], list[str]],
    paths: dict[str, list[int]],
    region_label: str,
) -> None:
    if Image is None or ImageDraw is None or not nodes:
        return

    scale = 2
    node_by_id = {node.node_id: node for node in nodes}
    colors = token_color_map(nodes)
    token_counts = Counter(node.token for node in nodes for _ in range(node.support))
    lanes = {token: i for i, (token, _) in enumerate(token_counts.most_common())}
    col_count = max(node.column for node in nodes)
    lane_count = len(lanes)
    left_pad = 120
    top_pad = 140
    x_step = 74
    y_step = 52
    node_w = 58
    node_h = 30
    width = left_pad + col_count * x_step + 180
    height = top_pad + max(1, lane_count) * y_step + 110

    image = Image.new("RGB", (width * scale, height * scale), "#fbfbf8")
    draw = ImageDraw.Draw(image)

    def s(value: float) -> int:
        return int(round(value * scale))

    def cx(node: Node) -> float:
        return left_pad + (node.column - 1) * x_step

    def cy(node: Node) -> float:
        return top_pad + lanes[node.token] * y_step

    title_font = load_font(22 * scale, bold=True)
    label_font = load_font(13 * scale, bold=True)
    small_font = load_font(12 * scale)
    draw.text((s(28), s(24)), f"IRF2BPL repeat-aware motif graph ({region_label})", fill="#18201c", font=title_font)
    draw.text(
        (s(28), s(50)),
        f"node = motif choice in aligned repeat column; edge width = sample support; paths = {len(paths)}",
        fill="#18201c",
        font=small_font,
    )

    for col in range(1, col_count + 1):
        x = left_pad + (col - 1) * x_step
        draw.line((s(x), s(top_pad - 28), s(x), s(height - 72)), fill="#e2e4de", width=s(1))
        draw.text((s(x - 7), s(top_pad - 56)), str(col), fill="#18201c", font=small_font)

    for token, lane in lanes.items():
        y = top_pad + lane * y_step
        label = token.replace("RAW:", "RAW ")
        draw.text((s(28), s(y - 10)), label, fill="#18201c", font=label_font)
        draw.rounded_rectangle(
            (s(78), s(y - 12), s(100), s(y + 10)),
            radius=s(4),
            fill=colors[token],
            outline="#44504a",
            width=s(1),
        )

    max_edge = max((len(v) for v in edges.values()), default=1)
    for (left, right), sample_list in sorted(edges.items(), key=lambda item: len(item[1])):
        a = node_by_id[left]
        b = node_by_id[right]
        support = len(sample_list)
        stroke = max(1, int(round((0.8 + 7.0 * math.sqrt(support / max_edge)) * scale)))
        color = "#59645e" if a.token == b.token else "#bf5b54"
        x1 = cx(a) + node_w / 2
        y1 = cy(a)
        x2 = cx(b) - node_w / 2
        y2 = cy(b)
        draw.line((s(x1), s(y1), s(x2), s(y2)), fill=color, width=stroke)

    for node in sorted(nodes, key=lambda n: (n.support, n.column)):
        x = cx(node) - node_w / 2
        y = cy(node) - node_h / 2
        fill = colors[node.token]
        draw.rounded_rectangle(
            (s(x), s(y), s(x + node_w), s(y + node_h)),
            radius=s(5),
            fill=fill,
            outline="#26332c",
            width=s(1),
        )
        draw.text((s(x + 6), s(y + 8)), node.token.replace("RAW:", "R"), fill="#18201c", font=small_font)
        draw.text((s(x + node_w - 19), s(y + 2)), str(node.support), fill="#18201c", font=small_font)

    draw.text((s(28), s(height - 46)), "Generated by tools/build_repeat_aware_graph.py", fill="#18201c", font=small_font)
    image = image.resize((width, height), Image.Resampling.LANCZOS)
    image.save(out_path)


def write_summary(
    out_path: Path,
    source: Path,
    region_label: str,
    records: list[tuple[str, str]],
    nodes: list[Node],
    edges: dict[tuple[int, int], list[str]],
    raw_nodes: list[Node],
    raw_edges: dict[tuple[int, int], list[str]],
    events: list[Event],
    alignment: list[list[str | None]],
    min_core_support: int,
    min_alt_support: int,
) -> None:
    token_support = Counter(node.token for node in nodes for _ in range(node.support))
    top_tokens = ", ".join(f"{token}:{count}" for token, count in token_support.most_common(12))
    column_count = len(alignment[0]) if alignment else 0
    event_counts = Counter(event.event_type for event in events)
    event_text = ", ".join(f"{event_type}:{count}" for event_type, count in event_counts.most_common())
    out_path.write_text(
        "\n".join(
            [
                "IRF2BPL repeat-aware motif graph summary",
                f"source_fasta: {source}",
                f"region_1based: {region_label}",
                f"samples: {len(records)}",
                f"alignment_columns: {column_count}",
                f"min_core_support: {min_core_support}",
                f"min_alt_support: {min_alt_support}",
                f"raw_nodes: {len(raw_nodes)}",
                f"raw_edges: {len(raw_edges)}",
                f"nodes: {len(nodes)}",
                f"edges: {len(edges)}",
                f"events: {len(events)}",
                f"event_types: {event_text}",
                f"top_tokens: {top_tokens}",
                "",
                "Interpretation:",
                "- Columns are aligned repeat-unit positions, not nucleotide coordinates.",
                "- Nodes are motif choices observed in each column.",
                "- Edges are observed transitions between consecutive non-gap nodes in each sample path.",
                "- The rendered graph keeps nodes and edges passing min_alt_support.",
                "- Low-support or singleton structures are preserved in repeat_aware_events.tsv.",
                "- Nodes passing min_core_support are the backbone candidates.",
            ]
        )
        + "\n",
        encoding="utf-8",
    )


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--fasta",
        type=Path,
        default=Path("IRF2BPL/sample_repeats/HPRC.IRF2BPL.fasta"),
        help="Input FASTA containing repeat-spanning haplotype sequences.",
    )
    parser.add_argument(
        "--gfa",
        type=Path,
        default=None,
        help="Input pggb/vg GFA. P/W paths are reconstructed and used as haplotype sequences.",
    )
    parser.add_argument("--start", type=int, default=250, help="1-based inclusive start.")
    parser.add_argument(
        "--end",
        type=int,
        default=360,
        help="1-based inclusive end. Use 0 to keep each input sequence at full length.",
    )
    parser.add_argument(
        "--motifs",
        default=",".join(DEFAULT_MOTIFS),
        help="Comma-separated motif priority list.",
    )
    parser.add_argument(
        "--out-dir",
        type=Path,
        default=Path("IRF2BPL_repeat_aware_graph"),
        help="Output directory.",
    )
    parser.add_argument(
        "--min-core-support",
        type=float,
        default=0.5,
        help="Backbone support cutoff. Use a fraction below 1, or an absolute sample count.",
    )
    parser.add_argument(
        "--min-alt-support",
        type=int,
        default=2,
        help="Minimum support for nodes/edges rendered as graph alternatives.",
    )
    parser.add_argument(
        "--singleton-mode",
        choices=["annotate", "keep"],
        default="annotate",
        help="How to handle singleton structures: annotate removes them from the rendered graph; keep renders all.",
    )
    parser.add_argument(
        "--max-gap-bridge",
        type=int,
        default=2,
        help="Maximum skipped aligned columns treated as a short gap bridge event.",
    )
    parser.add_argument(
        "--insertion-mode",
        choices=["block"],
        default="block",
        help="Insertion handling mode reserved for repeat-aware event output.",
    )
    parser.add_argument(
        "--alternation-mode",
        choices=["periodic-block", "off"],
        default="periodic-block",
        help="Alternating repeat handling mode reserved for repeat-aware event output.",
    )
    args = parser.parse_args()

    motifs = [item.strip().upper() for item in args.motifs.split(",") if item.strip()]
    source = args.gfa if args.gfa is not None else args.fasta
    records = read_gfa_paths(args.gfa) if args.gfa is not None else read_fasta(args.fasta)
    if not records:
        raise SystemExit(f"No records found: {source}")
    if args.start < 1 or (args.end != 0 and args.end < args.start):
        raise SystemExit("Invalid region. Expected 1-based start <= end, or end=0 for full length.")

    sliced_records: list[tuple[str, str]] = []
    for name, seq in records:
        if args.end == 0:
            if args.start > len(seq):
                raise SystemExit(f"Sequence {name} is shorter than requested start {args.start}")
            sliced_records.append((name, seq[args.start - 1 :]))
            continue
        if len(seq) < args.end:
            raise SystemExit(f"Sequence {name} is shorter than requested end {args.end}")
        sliced_records.append((name, seq[args.start - 1 : args.end]))

    samples = [name for name, _ in sliced_records]
    token_rows = [tokenize(seq, motifs) for _, seq in sliced_records]
    alignment = progressive_align(token_rows)
    raw_nodes, lookup = build_nodes(samples, alignment)
    raw_paths = {
        sample: row_node_path(row, lookup)
        for sample, row in zip(samples, alignment)
    }
    raw_edges = build_edges(raw_paths)
    min_core_support = support_cutoff(args.min_core_support, len(samples))
    effective_min_alt_support = 1 if args.singleton_mode == "keep" else args.min_alt_support
    nodes, paths, edges = filter_graph(raw_nodes, raw_paths, effective_min_alt_support)
    events = detect_repeat_events(
        raw_nodes,
        raw_edges,
        args.min_alt_support,
        min_core_support,
        args.max_gap_bridge,
    )

    args.out_dir.mkdir(parents=True, exist_ok=True)
    raw_out_dir = args.out_dir / "raw"
    raw_out_dir.mkdir(parents=True, exist_ok=True)
    write_fasta(args.out_dir / "repeat_aware_reconstructed_paths.fasta", records)
    gfa_path = args.out_dir / "repeat_aware_motif_graph.gfa"
    svg_path = args.out_dir / "repeat_aware_motif_graph.svg"
    png_path = args.out_dir / "repeat_aware_motif_graph.png"
    html_path = args.out_dir / "repeat_aware_motif_graph.html"
    write_gfa(gfa_path, nodes, edges, paths)
    write_tables(args.out_dir, nodes, edges, paths, samples, alignment)
    write_tables(raw_out_dir, raw_nodes, raw_edges, raw_paths, samples, alignment)
    write_events(args.out_dir, events)
    write_parameters(
        args.out_dir,
        min_core_support,
        effective_min_alt_support,
        args.singleton_mode,
        args.max_gap_bridge,
        args.insertion_mode,
        args.alternation_mode,
    )
    region_label = f"{args.start}-full" if args.end == 0 else f"{args.start}-{args.end}"
    write_svg(svg_path, nodes, edges, paths, region_label)
    write_png(png_path, nodes, edges, paths, region_label)
    write_html(svg_path, html_path)
    write_summary(
        args.out_dir / "repeat_aware_summary.txt",
        source,
        region_label,
        sliced_records,
        nodes,
        edges,
        raw_nodes,
        raw_edges,
        events,
        alignment,
        min_core_support,
        effective_min_alt_support,
    )

    print(f"records: {len(records)}")
    print(f"region: {args.start}-{args.end}")
    print(f"motif alignment columns: {len(alignment[0])}")
    print(f"raw nodes: {len(raw_nodes)}")
    print(f"raw edges: {len(raw_edges)}")
    print(f"rendered nodes: {len(nodes)}")
    print(f"rendered edges: {len(edges)}")
    print(f"events: {len(events)}")
    print(f"out_dir: {args.out_dir}")
    print(f"html: {html_path}")
    if png_path.exists():
        print(f"png: {png_path}")


if __name__ == "__main__":
    main()
