#!/usr/bin/env python3
"""
Build a pggb-preserving hybrid GFA.

Non-repeat sequence keeps the original pggb segment structure. Only the chosen
repeat interval is replaced by a repeat-aware motif subgraph. If the repeat
boundary cuts through a pggb segment, only that boundary segment is split.
"""

from __future__ import annotations

import argparse
import html
import re
import sys
from collections import Counter, defaultdict
from dataclasses import dataclass
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

from build_repeat_aware_graph import (  # noqa: E402
    DEFAULT_MOTIFS,
    Node,
    build_edges,
    build_nodes,
    clean_name,
    filter_graph,
    gfa_name,
    progressive_align,
    read_gfa_paths,
    reverse_complement,
    row_node_path,
    support_cutoff,
    token_color_map,
    tokenize,
)


@dataclass(frozen=True)
class Step:
    segment: str
    orient: str


@dataclass
class SplitSegment:
    name: str
    source_segment: str
    source_orient: str
    path_start: int
    path_end: int
    sequence: str
    samples: list[str]


@dataclass(frozen=True)
class RepeatInterval:
    start: int
    end: int
    source: str


def parse_gfa(path: Path) -> tuple[dict[str, str], dict[str, list[Step]]]:
    segments: dict[str, str] = {}
    paths: dict[str, list[Step]] = {}
    with path.open("r", encoding="utf-8") as handle:
        for line in handle:
            line = line.rstrip("\n")
            if not line:
                continue
            fields = line.split("\t")
            if fields[0] == "S" and len(fields) >= 3:
                segments[fields[1]] = fields[2].upper()
            elif fields[0] == "P" and len(fields) >= 3:
                steps: list[Step] = []
                for item in fields[2].split(","):
                    if not item:
                        continue
                    orient = item[-1]
                    segment = item[:-1] if orient in {"+", "-"} else item
                    steps.append(Step(segment, orient if orient in {"+", "-"} else "+"))
                paths[fields[1]] = steps
            elif fields[0] == "W" and len(fields) >= 7:
                sample = fields[1]
                haplotype = fields[2]
                name = f"{sample}_{haplotype}" if haplotype != "*" else sample
                steps = [
                    Step(segment, "+" if orient == ">" else "-")
                    for orient, segment in re.findall(r"([<>])([^<>]+)", fields[6])
                ]
                paths[name] = steps
    if not paths:
        raise SystemExit(f"No P or W paths found in GFA: {path}")
    return segments, paths


def oriented_sequence(sequence: str, orient: str) -> str:
    return reverse_complement(sequence) if orient == "-" else sequence


def token_length(token: str) -> int:
    return len(token[4:]) if token.startswith("RAW:") else len(token)


def read_repeat_regions(path: Path) -> dict[str, RepeatInterval]:
    regions: dict[str, RepeatInterval] = {}
    with path.open("r", encoding="utf-8") as handle:
        for line_number, line in enumerate(handle, start=1):
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            fields = re.split(r"\t|,", line)
            if fields[0].lower() in {"sample", "path", "name"}:
                continue
            if len(fields) < 3:
                raise SystemExit(f"Invalid repeat region line {line_number}: expected sample,start,end")
            sample = fields[0]
            try:
                start = int(fields[1])
                end = int(fields[2])
            except ValueError as exc:
                raise SystemExit(f"Invalid repeat coordinates on line {line_number}: {line}") from exc
            if start < 1 or end < start:
                raise SystemExit(f"Invalid repeat interval on line {line_number}: {line}")
            regions[sample] = RepeatInterval(start, end, f"regions:{path.name}")
    if not regions:
        raise SystemExit(f"No repeat regions found in {path}")
    return regions


def auto_detect_repeat_interval(
    sequence: str,
    motifs: list[str],
    min_repeat_units: int,
    max_interrupt_bp: int,
) -> RepeatInterval:
    tokens = tokenize(sequence, motifs)
    motif_set = set(motifs)
    best: tuple[int, int, int, int] | None = None
    current_start: int | None = None
    current_end = 0
    current_units = 0
    current_interrupt = 0
    pos = 1

    def close_current() -> None:
        nonlocal best, current_start, current_end, current_units, current_interrupt
        if current_start is None or current_units < min_repeat_units:
            return
        length = current_end - current_start + 1
        score = current_units * 1000 + length - current_interrupt * 10
        candidate = (score, current_start, current_end, current_units)
        if best is None or candidate > best:
            best = candidate

    for token in tokens:
        length = token_length(token)
        is_motif = token in motif_set
        is_short_interrupt = token.startswith("RAW:") and length <= max_interrupt_bp
        if is_motif:
            if current_start is None:
                current_start = pos
                current_units = 0
                current_interrupt = 0
            current_units += 1
            current_end = pos + length - 1
        elif is_short_interrupt and current_start is not None:
            current_interrupt += length
            current_end = pos + length - 1
        else:
            close_current()
            current_start = None
            current_units = 0
            current_interrupt = 0
        pos += length
    close_current()

    if best is None:
        raise SystemExit(
            "Could not auto-detect repeat interval. Provide --repeat-regions or lower --auto-min-repeat-units."
        )
    _score, start, end, _units = best
    return RepeatInterval(start, end, "auto")


def resolve_repeat_intervals(
    samples: list[str],
    records: dict[str, str],
    motifs: list[str],
    repeat_start: int,
    repeat_end: int,
    repeat_regions: Path | None,
    auto_repeat_window: bool,
    auto_min_repeat_units: int,
    auto_max_interrupt_bp: int,
) -> dict[str, RepeatInterval]:
    if repeat_regions is not None:
        regions = read_repeat_regions(repeat_regions)
        missing = [sample for sample in samples if sample not in regions]
        if missing:
            preview = ", ".join(missing[:8])
            raise SystemExit(f"Repeat region table is missing {len(missing)} paths, first: {preview}")
        return {sample: regions[sample] for sample in samples}

    if auto_repeat_window:
        return {
            sample: auto_detect_repeat_interval(
                records[sample],
                motifs,
                min_repeat_units=auto_min_repeat_units,
                max_interrupt_bp=auto_max_interrupt_bp,
            )
            for sample in samples
        }

    if repeat_start < 1 or repeat_end < repeat_start:
        raise SystemExit("--repeat-start/--repeat-end must define a valid 1-based interval")
    return {sample: RepeatInterval(repeat_start, repeat_end, "fixed") for sample in samples}


def split_name(source_segment: str, orient: str, path_start: int, path_end: int) -> str:
    safe_orient = "plus" if orient == "+" else "minus"
    return f"PGGB_SPLIT_{clean_name(source_segment)}_{safe_orient}_{path_start}_{path_end}"


def add_split(
    splits: dict[tuple[str, str, int, int, str], SplitSegment],
    source_segment: str,
    orient: str,
    path_start: int,
    path_end: int,
    sequence: str,
    sample: str,
) -> str:
    key = (source_segment, orient, path_start, path_end, sequence)
    if key not in splits:
        splits[key] = SplitSegment(
            name=split_name(source_segment, orient, path_start, path_end),
            source_segment=source_segment,
            source_orient=orient,
            path_start=path_start,
            path_end=path_end,
            sequence=sequence,
            samples=[],
        )
    if sample not in splits[key].samples:
        splits[key].samples.append(sample)
    return splits[key].name


def build_repeat_module(
    samples: list[str],
    repeat_by_sample: dict[str, str],
    motifs: list[str],
    min_alt_support: int,
    keep_low_support: bool,
) -> tuple[list[Node], dict[str, list[int]], dict[tuple[int, int], list[str]], list[list[str | None]]]:
    token_rows = [tokenize(repeat_by_sample[sample], motifs) for sample in samples]
    alignment = progressive_align(token_rows)
    raw_nodes, lookup = build_nodes(samples, alignment)
    raw_paths = {
        sample: row_node_path(row, lookup)
        for sample, row in zip(samples, alignment)
    }
    if keep_low_support:
        return raw_nodes, raw_paths, build_edges(raw_paths), alignment
    nodes, paths, edges = filter_graph(raw_nodes, raw_paths, min_alt_support=min_alt_support)
    return nodes, paths, edges, alignment


def edge_tier(support: int, min_core_support: int, min_alt_support: int) -> str:
    if support >= min_core_support:
        return "core"
    if support >= min_alt_support:
        return "alt"
    return "private"


def repeat_copy_rows(
    samples: list[str],
    alignment: list[list[str | None]],
    motifs: list[str],
) -> list[dict[str, object]]:
    motif_set = set(motifs)
    rows: list[dict[str, object]] = []
    for sample, row in zip(samples, alignment):
        counts = Counter(token for token in row if token in motif_set)
        raw_count = sum(1 for token in row if token is not None and token.startswith("RAW:"))
        gap_count = sum(1 for token in row if token is None)
        tokens = [token if token is not None else "-" for token in row]
        pattern = " ".join("INS" if token.startswith("RAW:") else token for token in tokens)
        item: dict[str, object] = {
            "sample": sample,
            "total": sum(counts.values()),
            "insertion": raw_count,
            "gap": gap_count,
            "path_pattern": pattern,
        }
        for motif in motifs:
            item[motif] = counts[motif]
        rows.append(item)
    return rows


def sort_copy_rows(rows: list[dict[str, object]], sort_by: str) -> list[dict[str, object]]:
    keys = [key.strip() for key in sort_by.split(",") if key.strip()]
    if not keys:
        keys = ["total", "CAG", "path-pattern", "sample-name"]

    def value(row: dict[str, object], key: str):
        if key in {"sample", "sample-name"}:
            return str(row["sample"])
        if key in {"path-pattern", "pattern"}:
            return str(row["path_pattern"])
        return -int(row.get(key, 0))

    return sorted(rows, key=lambda row: tuple(value(row, key) for key in keys))


def group_copy_rows(rows: list[dict[str, object]]) -> list[dict[str, object]]:
    grouped: dict[str, list[dict[str, object]]] = defaultdict(list)
    for row in rows:
        grouped[str(row["path_pattern"])].append(row)
    groups: list[dict[str, object]] = []
    for index, (pattern, members) in enumerate(
        sorted(grouped.items(), key=lambda item: (-len(item[1]), item[0])),
        start=1,
    ):
        first = members[0]
        label = f"Group {index}"
        groups.append(
            {
                "group": label,
                "size": len(members),
                "representative": first["sample"],
                "total": first["total"],
                "CAG": first.get("CAG", 0),
                "CAA": first.get("CAA", 0),
                "GCG": first.get("GCG", 0),
                "GCC": first.get("GCC", 0),
                "insertion": first["insertion"],
                "gap": first["gap"],
                "pattern": pattern,
                "samples": ",".join(str(row["sample"]) for row in members),
                "members": members,
            }
        )
    return groups


def write_copy_counts(
    out_dir: Path,
    rows: list[dict[str, object]],
    motifs: list[str],
) -> None:
    with (out_dir / "repeat_region_copy_counts.tsv").open("w", encoding="utf-8", newline="\n") as out:
        columns = ["sample", "total"] + motifs + ["insertion", "gap", "path_pattern"]
        out.write("\t".join(columns) + "\n")
        for row in rows:
            out.write("\t".join(str(row.get(column, 0)) for column in columns) + "\n")


def write_groups(out_dir: Path, groups: list[dict[str, object]]) -> None:
    with (out_dir / "repeat_region_groups.tsv").open("w", encoding="utf-8", newline="\n") as out:
        columns = [
            "group",
            "size",
            "representative",
            "total",
            "CAG",
            "CAA",
            "GCG",
            "GCC",
            "insertion",
            "gap",
            "samples",
            "pattern",
        ]
        out.write("\t".join(columns) + "\n")
        for group in groups:
            out.write("\t".join(str(group.get(column, "")) for column in columns) + "\n")


def write_repeat_intervals(out_dir: Path, intervals: dict[str, RepeatInterval]) -> None:
    with (out_dir / "repeat_region_intervals.tsv").open("w", encoding="utf-8", newline="\n") as out:
        out.write("sample\tstart\tend\tlength\tsource\n")
        for sample, interval in sorted(intervals.items()):
            out.write(
                f"{sample}\t{interval.start}\t{interval.end}\t"
                f"{interval.end - interval.start + 1}\t{interval.source}\n"
            )


def token_css(token: str, colors: dict[str, str]) -> tuple[str, str, str]:
    if token == "-":
        return "#e6e7e1", "#b7bbb2", "gap"
    if token.startswith("RAW:"):
        return "#d8d8d8", "#2e3330", "ins"
    return colors.get(token, "#d7e8df"), "#58635d", "motif"


def write_repeat_tracks_html(
    out_path: Path,
    samples: list[str],
    alignment: list[list[str | None]],
    sorted_rows: list[dict[str, object]],
    groups: list[dict[str, object]],
    repeat_label: str,
) -> None:
    sample_to_row = {sample: row for sample, row in zip(samples, alignment)}
    token_counts = Counter(token for row in alignment for token in row if token is not None)
    colors = token_color_map(
        [Node(i + 1, i + 1, token, count, []) for i, (token, count) in enumerate(token_counts.items())]
    )
    col_count = len(alignment[0]) if alignment else 0
    group_by_sample: dict[str, str] = {}
    for group in groups:
        for member in group["members"]:
            group_by_sample[str(member["sample"])] = str(group["group"])

    parts = [
        "<!doctype html>",
        '<html lang="zh-CN"><head><meta charset="utf-8">',
        "<title>Repeat region path tracks</title>",
        "<style>",
        "body{margin:0;background:#f7f8f4;color:#17201b;font-family:Arial,'Microsoft YaHei',sans-serif}",
        "header{position:sticky;top:0;z-index:3;background:#17201b;color:white;padding:14px 18px}",
        "main{padding:16px 18px 28px}",
        ".panel{background:white;border:1px solid #d9ddd5;border-radius:6px;padding:12px;margin-bottom:14px}",
        ".legend{display:flex;gap:10px;flex-wrap:wrap;font-size:12px}.chip{display:inline-flex;align-items:center;gap:5px}",
        ".sw{width:20px;height:14px;border:1px solid #5b655f;border-radius:3px;display:inline-block}",
        ".tracks{overflow:auto;border:1px solid #d9ddd5;background:white;border-radius:6px}",
        "table{border-collapse:separate;border-spacing:0;font-size:12px}",
        "th,td{padding:2px 4px;border-bottom:1px solid #eceee9;white-space:nowrap}",
        "th{position:sticky;top:0;background:#eef1eb;z-index:2}",
        ".sample{position:sticky;left:0;background:white;z-index:1;font-weight:700;min-width:120px}",
        "th.sample{background:#eef1eb;z-index:4}.num{text-align:right;color:#3a443e}",
        ".block{display:inline-flex;width:26px;height:18px;align-items:center;justify-content:center;border-radius:3px;border:1px solid #58635d;font-size:9px;line-height:1}",
        ".gap{color:#777;border-color:#c3c7bf}.ins{font-weight:700;border-width:2px}",
        ".group{color:#5a665f;font-size:11px}",
        "details{margin:8px 0}summary{cursor:pointer;font-weight:700}",
        "</style></head><body>",
        "<header><strong>repeat_region_tracks.html</strong>"
        f"<div>repeat region: {html.escape(repeat_label)}; columns: {col_count}; rows sorted by selected metrics</div></header>",
        "<main>",
        '<section class="panel"><strong>Motif legend</strong><div class="legend">',
    ]
    for token, _count in token_counts.most_common():
        fill, stroke, klass = token_css(token, colors)
        label = "INS/RAW" if token.startswith("RAW:") else token
        parts.append(
            f'<span class="chip"><span class="sw {klass}" style="background:{fill};border-color:{stroke}"></span>{html.escape(label)}</span>'
        )
    parts.append('<span class="chip"><span class="sw gap" style="background:#e6e7e1"></span>gap</span>')
    parts.append("</div></section>")

    parts.append('<section class="panel"><strong>Haplotype groups</strong>')
    for group in groups:
        parts.append(
            f'<details><summary>{html.escape(str(group["group"]))}: {group["size"]} paths; '
            f'total={group["total"]}, CAG={group["CAG"]}, CAA={group["CAA"]}, '
            f'GCG={group["GCG"]}, GCC={group["GCC"]}, INS={group["insertion"]}, gap={group["gap"]}</summary>'
            f'<div>{html.escape(str(group["samples"]))}</div></details>'
        )
    parts.append("</section>")

    parts.append('<section class="tracks"><table><thead><tr>')
    for header in ["sample", "group", "total", "CAG", "CAA", "GCG", "GCC", "INS", "gap"]:
        klass = "sample" if header == "sample" else "num"
        parts.append(f'<th class="{klass}">{header}</th>')
    for col in range(1, col_count + 1):
        parts.append(f"<th>C{col:03d}</th>")
    parts.append("</tr></thead><tbody>")

    for row_info in sorted_rows:
        sample = str(row_info["sample"])
        row = sample_to_row[sample]
        parts.append("<tr>")
        parts.append(f'<td class="sample">{html.escape(sample)}</td>')
        parts.append(f'<td class="group">{html.escape(group_by_sample.get(sample, ""))}</td>')
        for key in ["total", "CAG", "CAA", "GCG", "GCC", "insertion", "gap"]:
            label = "INS" if key == "insertion" else key
            parts.append(f'<td class="num" title="{label}">{row_info.get(key, 0)}</td>')
        for token in row:
            text = "-" if token is None else token
            fill, stroke, klass = token_css(text, colors)
            label = "INS" if text.startswith("RAW:") else text
            parts.append(
                f'<td><span class="block {klass}" style="background:{fill};border-color:{stroke}" '
                f'title="{html.escape(text)}">{html.escape(label.replace("RAW:", ""))}</span></td>'
            )
        parts.append("</tr>")
    parts.append("</tbody></table></section></main></body></html>")
    out_path.write_text("\n".join(parts), encoding="utf-8")


def write_repeat_motif_graph_html(
    out_path: Path,
    repeat_nodes: list[Node],
    repeat_edges: dict[tuple[int, int], list[str]],
    min_core_support: int,
    min_alt_support: int,
    show_private_events: bool,
) -> None:
    if not repeat_nodes:
        out_path.write_text("<!doctype html><meta charset='utf-8'><p>No repeat nodes.</p>", encoding="utf-8")
        return
    node_by_id = {node.node_id: node for node in repeat_nodes}
    colors = token_color_map(repeat_nodes)
    lanes = {
        token: index
        for index, (token, _count) in enumerate(
            Counter(node.token for node in repeat_nodes for _ in range(max(1, node.support))).most_common()
        )
    }
    col_count = max(node.column for node in repeat_nodes)
    lane_count = max(1, len(lanes))
    left_pad = 130
    top_pad = 130
    x_step = 70
    y_step = 48
    node_w = 58
    node_h = 28
    width = left_pad + col_count * x_step + 160
    height = top_pad + lane_count * y_step + 90

    def cx(node: Node) -> float:
        return left_pad + (node.column - 1) * x_step

    def cy(node: Node) -> float:
        return top_pad + lanes[node.token] * y_step

    parts = [
        "<!doctype html>",
        '<html lang="zh-CN"><head><meta charset="utf-8"><title>Repeat motif graph</title>',
        "<style>body{margin:0;background:#f7f8f4;font-family:Arial,'Microsoft YaHei',sans-serif}"
        "header{background:#17201b;color:white;padding:14px 18px}main{overflow:auto;padding:16px}"
        "svg{background:white;border:1px solid #d9ddd5;border-radius:6px}.small{font-size:12px}.label{font-size:13px;font-weight:700}"
        ".node{stroke:#26332c;stroke-width:1}.edge{fill:none;stroke-linecap:round}</style></head><body>",
        "<header><strong>repeat_region_motif_graph.html</strong>"
        f"<div>core edges: support >= {min_core_support}; alt edges: support >= {min_alt_support}; "
        f"private edges shown: {show_private_events}</div></header><main>",
        f'<svg width="{width}" height="{height}" viewBox="0 0 {width} {height}">',
        f'<rect width="{width}" height="{height}" fill="#ffffff"/>',
    ]
    for col in range(1, col_count + 1):
        x = left_pad + (col - 1) * x_step
        parts.append(f'<line x1="{x}" y1="{top_pad - 25}" x2="{x}" y2="{height - 55}" stroke="#e4e7e0"/>')
        parts.append(f'<text x="{x - 16}" y="{top_pad - 40}" class="small">C{col:03d}</text>')
    for token, lane in lanes.items():
        y = top_pad + lane * y_step
        fill, stroke, klass = token_css(token, colors)
        parts.append(f'<text x="22" y="{y + 5}" class="label">{html.escape(token)}</text>')
        parts.append(f'<rect x="88" y="{y - 11}" width="22" height="22" rx="4" fill="{fill}" stroke="{stroke}" class="{klass}"/>')

    for (left, right), samples in sorted(repeat_edges.items(), key=lambda item: len(item[1])):
        support = len(samples)
        tier = edge_tier(support, min_core_support, min_alt_support)
        if tier == "private" and not show_private_events:
            continue
        a = node_by_id[left]
        b = node_by_id[right]
        stroke = {"core": "#23352d", "alt": "#b54f48", "private": "#9da49e"}[tier]
        width_px = {"core": 5.5, "alt": 2.8, "private": 1.2}[tier]
        dash = ' stroke-dasharray="4 4"' if tier == "private" else ""
        x1 = cx(a) + node_w / 2
        x2 = cx(b) - node_w / 2
        y1 = cy(a)
        y2 = cy(b)
        mx = (x1 + x2) / 2
        title = html.escape(f"{a.name} -> {b.name}; {tier}; support={support}; samples={','.join(samples[:20])}")
        parts.append(
            f'<path class="edge" d="M{x1:.1f},{y1:.1f} C{mx:.1f},{y1:.1f} {mx:.1f},{y2:.1f} {x2:.1f},{y2:.1f}" '
            f'stroke="{stroke}" stroke-width="{width_px}" opacity="0.78"{dash}><title>{title}</title></path>'
        )

    for node in sorted(repeat_nodes, key=lambda item: (item.column, item.token)):
        x = cx(node) - node_w / 2
        y = cy(node) - node_h / 2
        fill, stroke, klass = token_css(node.token, colors)
        title = html.escape(f"{node.name}; support={node.support}; samples={','.join(node.samples[:25])}")
        label = node.token.replace("RAW:", "INS:")
        parts.append(
            f'<g><title>{title}</title><rect class="node {klass}" x="{x:.1f}" y="{y:.1f}" width="{node_w}" height="{node_h}" '
            f'rx="4" fill="{fill}" stroke="{stroke}"/>'
            f'<text x="{x + 5:.1f}" y="{y + 18:.1f}" class="small">{html.escape(label[:8])}</text>'
            f'<text x="{x + node_w - 18:.1f}" y="{y + 10:.1f}" class="small">{node.support}</text></g>'
        )
    parts.append("</svg></main></body></html>")
    out_path.write_text("\n".join(parts), encoding="utf-8")


def build_node_metadata(
    original_segments: dict[str, str],
    used_original_segments: set[str],
    splits: dict[tuple[str, str, int, int, str], SplitSegment],
    repeat_nodes: list[Node],
    repeat_name_by_id: dict[int, str],
) -> dict[str, dict[str, object]]:
    metadata: dict[str, dict[str, object]] = {}
    for segment in used_original_segments:
        metadata[segment] = {
            "region": "nonrepeat",
            "type": "PGGB",
            "token": "",
            "length": len(original_segments[segment]),
            "label": segment,
        }
    for split in splits.values():
        metadata[split.name] = {
            "region": "boundary",
            "type": "PGGB_SPLIT",
            "token": "",
            "length": len(split.sequence),
            "label": split.name.replace("PGGB_SPLIT_", "split_"),
        }
    for node in repeat_nodes:
        name = repeat_name_by_id[node.node_id]
        metadata[name] = {
            "region": "repeat",
            "type": "RAW" if node.token.startswith("RAW:") else "MOTIF",
            "token": node.token,
            "length": len(node.sequence),
            "label": node.token.replace("RAW:", "INS:"),
            "column": node.column,
            "support": node.support,
        }
    return metadata


def write_full_sequence_path_order(
    out_dir: Path,
    paths: dict[str, list[Step]],
    node_metadata: dict[str, dict[str, object]],
) -> None:
    with (out_dir / "full_sequence_path_order.tsv").open("w", encoding="utf-8", newline="\n") as out:
        out.write("sample\tstep\tnode_id\torient\tregion\ttype\tpath_start\tpath_end\tlength\ttoken\n")
        for sample, steps in paths.items():
            pos = 1
            for index, step in enumerate(steps, start=1):
                info = node_metadata[step.segment]
                length = int(info["length"])
                start = pos
                end = pos + length - 1
                pos = end + 1
                out.write(
                    f"{sample}\t{index}\t{step.segment}\t{step.orient}\t{info['region']}\t"
                    f"{info['type']}\t{start}\t{end}\t{length}\t{info.get('token', '')}\n"
                )


def write_full_sequence_tracks_html(
    out_path: Path,
    paths: dict[str, list[Step]],
    node_metadata: dict[str, dict[str, object]],
    sorted_rows: list[dict[str, object]],
    intervals: dict[str, RepeatInterval],
    repeat_label: str,
) -> None:
    samples = [str(row["sample"]) for row in sorted_rows if str(row["sample"]) in paths]
    if not samples:
        samples = list(paths)
    max_len = 1
    for steps in paths.values():
        max_len = max(max_len, sum(int(node_metadata[step.segment]["length"]) for step in steps))

    token_counts = Counter(
        str(info["token"])
        for info in node_metadata.values()
        if info["region"] == "repeat" and info.get("token")
    )
    colors = token_color_map(
        [Node(i + 1, i + 1, token, count, []) for i, (token, count) in enumerate(token_counts.items())]
    )

    parts = [
        "<!doctype html>",
        '<html lang="zh-CN"><head><meta charset="utf-8"><title>Full sequence tracks</title>',
        "<style>",
        "body{margin:0;background:#f7f8f4;color:#17201b;font-family:Arial,'Microsoft YaHei',sans-serif}",
        "header{position:sticky;top:0;z-index:5;background:#17201b;color:white;padding:14px 18px}",
        "main{padding:16px 18px 28px}.panel{background:white;border:1px solid #d9ddd5;border-radius:6px;padding:12px;margin-bottom:14px}",
        ".wrap{overflow:auto;border:1px solid #d9ddd5;background:white;border-radius:6px}.row{display:flex;align-items:center;border-bottom:1px solid #eceee9;min-height:30px}",
        ".sample{position:sticky;left:0;z-index:2;background:white;width:150px;min-width:150px;padding:4px 8px;font-size:12px;font-weight:700;border-right:1px solid #d9ddd5}",
        ".track{position:relative;width:1600px;min-width:1600px;height:24px;margin:3px 8px;background:#f1f3ee;border-radius:4px;overflow:hidden}",
        ".axis{position:relative;width:1600px;min-width:1600px;height:34px;margin:0 8px}.tick{position:absolute;top:18px;height:9px;border-left:1px solid #758078;font-size:10px;color:#58635d;padding-left:3px}",
        ".repeat-band{position:absolute;top:0;height:100%;background:rgba(181,79,72,.12);border-left:2px solid #b54f48;border-right:2px solid #b54f48;pointer-events:none}",
        ".seg{position:absolute;top:4px;height:16px;border-radius:3px;border:1px solid #7b8580;box-sizing:border-box;overflow:hidden;text-align:center;font-size:9px;line-height:14px;white-space:nowrap}",
        ".nonrepeat{background:#cfd7d1;color:#24302a}.boundary{background:#f2d8c5;border-color:#9f6b43;color:#442812}.repeat{font-weight:700}",
        ".raw{background:#d8d8d8;border:2px solid #2e3330}.legend{display:flex;gap:12px;flex-wrap:wrap;font-size:12px}.sw{display:inline-block;width:28px;height:14px;border:1px solid #66716b;border-radius:3px;vertical-align:middle;margin-right:5px}",
        "</style></head><body>",
        "<header><strong>full_sequence_tracks.html</strong>"
        f"<div>Nodes are ordered by the original full path. Repeat module is inserted at {html.escape(repeat_label)}.</div></header><main>",
        '<section class="panel"><strong>Legend</strong><div class="legend">'
        '<span><span class="sw" style="background:#cfd7d1"></span>original pggb non-repeat node</span>'
        '<span><span class="sw" style="background:#f2d8c5"></span>boundary split node</span>'
        '<span><span class="sw" style="background:rgba(181,79,72,.12);border-color:#b54f48"></span>repeat interval position</span>',
    ]
    for token, _count in token_counts.most_common():
        fill, stroke, klass = token_css(token, colors)
        label = "INS/RAW" if token.startswith("RAW:") else token
        parts.append(f'<span><span class="sw {klass}" style="background:{fill};border-color:{stroke}"></span>{html.escape(label)}</span>')
    parts.extend(["</div></section>", '<section class="wrap">'])

    parts.append('<div class="row"><div class="sample">coordinate</div><div class="axis">')
    for frac in [0, 0.25, 0.5, 0.75, 1.0]:
        left = frac * 100
        coord = int(round(1 + frac * (max_len - 1)))
        parts.append(f'<span class="tick" style="left:{left:.3f}%">{coord}</span>')
    parts.append(
        "</div></div>"
    )

    for sample in samples:
        steps = paths[sample]
        path_len = sum(int(node_metadata[step.segment]["length"]) for step in steps)
        interval = intervals[sample]
        repeat_width = max(2.0, (interval.end - interval.start + 1) / max_len * 100)
        repeat_left = max(0.0, (interval.start - 1) / max_len * 100)
        pos = 1
        parts.append(f'<div class="row"><div class="sample">{html.escape(sample)}</div><div class="track">')
        parts.append(
            f'<span class="repeat-band" title="repeat {interval.start}-{interval.end} ({interval.source})" '
            f'style="left:{repeat_left:.4f}%;width:{repeat_width:.4f}%"></span>'
        )
        for step in steps:
            info = node_metadata[step.segment]
            length = int(info["length"])
            left = (pos - 1) / max_len * 100
            width = max(0.16, length / max_len * 100)
            region = str(info["region"])
            token = str(info.get("token", ""))
            label = str(info["label"])
            title = (
                f"{step.segment}{step.orient}; {region}; {info['type']}; "
                f"{pos}-{pos + length - 1}; len={length}"
            )
            if region == "repeat":
                fill, stroke, klass = token_css(token, colors)
                cls = "seg repeat raw" if token.startswith("RAW:") else "seg repeat"
                text = html.escape(label[:5])
                style = f"left:{left:.4f}%;width:{width:.4f}%;background:{fill};border-color:{stroke}"
            else:
                cls = f"seg {region}"
                text = html.escape(label if width > 2.2 else "")
                style = f"left:{left:.4f}%;width:{width:.4f}%"
            parts.append(f'<span class="{cls}" style="{style}" title="{html.escape(title)}">{text}</span>')
            pos += length
        parts.append(f'</div><div style="font-size:11px;color:#58635d;width:70px">len={path_len}</div></div>')
    parts.append("</section></main></body></html>")
    out_path.write_text("\n".join(parts), encoding="utf-8")


def write_overview_html(
    out_path: Path,
    repeat_label: str,
    pggb_nodes: int,
    boundary_nodes: int,
    repeat_nodes: int,
    edges: int,
    paths: int,
) -> None:
    out_path.write_text(
        f"""<!doctype html>
<html lang="zh-CN"><head><meta charset="utf-8"><title>PGGB repeat module overview</title>
<style>
body{{margin:0;background:#f7f8f4;color:#17201b;font-family:Arial,'Microsoft YaHei',sans-serif}}
header{{background:#17201b;color:white;padding:14px 18px}}main{{padding:18px}}
.module{{display:grid;grid-template-columns:1fr 210px 1fr;gap:12px;align-items:center;margin:28px 0}}
.box{{border:1px solid #cfd5cc;background:white;border-radius:6px;padding:18px;text-align:center}}
.repeat{{border:2px solid #b54f48;background:#fff7f6}}.arrow{{height:2px;background:#758078}}
.grid{{display:grid;grid-template-columns:repeat(5,minmax(120px,1fr));gap:10px}}.metric{{background:white;border:1px solid #d9ddd5;border-radius:6px;padding:12px}}
a{{color:#8f302b}}
</style></head><body><header><strong>overview_pggb_repeat_modules.html</strong>
<div>Full graph keeps pggb style; repeat region {html.escape(repeat_label)} is expanded as a motif module.</div></header>
<main>
<div class="module">
  <div class="box">Left pggb graph<br><small>original non-repeat S/L/P structure</small></div>
  <div class="box repeat">repeat-aware motif module<br><small>CAG / CAA / GCG / GCC / RAW</small></div>
  <div class="box">Right pggb graph<br><small>original non-repeat S/L/P structure</small></div>
</div>
<section class="grid">
<div class="metric"><strong>{pggb_nodes}</strong><br>pggb non-repeat nodes kept</div>
<div class="metric"><strong>{boundary_nodes}</strong><br>boundary split nodes</div>
<div class="metric"><strong>{repeat_nodes}</strong><br>repeat motif/RAW nodes</div>
<div class="metric"><strong>{edges}</strong><br>hybrid graph edges</div>
<div class="metric"><strong>{paths}</strong><br>paths</div>
</section>
<p>Open <a href="full_sequence_tracks.html">full_sequence_tracks.html</a> to see where the repeat module sits in each full path, 
<a href="repeat_region_tracks.html">repeat_region_tracks.html</a> for per-path repeat differences, 
<a href="repeat_region_motif_graph.html">repeat_region_motif_graph.html</a> for core/alt graph structure, and 
<a href="repeat_region_copy_counts.tsv">repeat_region_copy_counts.tsv</a> for counts.</p>
</main></body></html>
""",
        encoding="utf-8",
    )


def write_gfa(
    out_path: Path,
    original_segments: dict[str, str],
    used_original_segments: set[str],
    splits: dict[tuple[str, str, int, int, str], SplitSegment],
    repeat_nodes: list[Node],
    repeat_name_by_id: dict[int, str],
    edges: dict[tuple[str, str, str, str], list[str]],
    paths: dict[str, list[Step]],
    repeat_label: str,
    node_metadata: dict[str, dict[str, object]],
    node_order: dict[str, tuple[int, int]],
) -> None:
    def order_key(node_id: str) -> tuple[int, int, str]:
        start, end = node_order.get(node_id, (10**12, 10**12))
        return start, end, node_id

    with out_path.open("w", encoding="utf-8", newline="\n") as out:
        out.write("H\tVN:Z:1.0\tTS:Z:pggb-preserving-repeat-aware\n")
        out.write(f"H\tRT:Z:{repeat_label}\n")

        segment_lines: list[tuple[tuple[int, int, str], str]] = []
        for segment in used_original_segments:
            start, end = node_order.get(segment, (0, 0))
            segment_lines.append(
                (
                    order_key(segment),
                    f"S\t{segment}\t{original_segments[segment]}\t"
                    f"TP:Z:PGGB\tRG:Z:nonrepeat\tPO:i:{start}\tPE:i:{end}\n",
                )
            )

        for split in splits.values():
            start, end = node_order.get(split.name, (split.path_start, split.path_end))
            segment_lines.append(
                (
                    order_key(split.name),
                    f"S\t{split.name}\t{split.sequence}\t"
                    f"TP:Z:PGGB_SPLIT\tRG:Z:boundary\t"
                    f"OS:Z:{split.source_segment}\tOO:Z:{split.source_orient}\t"
                    f"BS:i:{split.path_start}\tBE:i:{split.path_end}\t"
                    f"PO:i:{start}\tPE:i:{end}\t"
                    f"SC:i:{len(split.samples)}\tSM:Z:{','.join(split.samples)}\n",
                )
            )

        for node in repeat_nodes:
            name = repeat_name_by_id[node.node_id]
            node_type = "RAW" if node.token.startswith("RAW:") else "MOTIF"
            start, end = node_order.get(name, (0, 0))
            segment_lines.append(
                (
                    order_key(name),
                    f"S\t{name}\t{node.sequence}\t"
                    f"SN:Z:{node.name}\tMT:Z:{node.token}\tCL:i:{node.column}\t"
                    f"PO:i:{start}\tPE:i:{end}\t"
                    f"SC:i:{node.support}\tTP:Z:{node_type}\tRG:Z:repeat\t"
                    f"SM:Z:{','.join(node.samples)}\n",
                )
            )

        for _key, line in sorted(segment_lines, key=lambda item: item[0]):
            out.write(line)

        for (left, left_orient, right, right_orient), samples in sorted(
            edges.items(),
            key=lambda item: (
                order_key(item[0][0]),
                order_key(item[0][2]),
                item[0][1],
                item[0][3],
            ),
        ):
            if left == right and left_orient == right_orient:
                continue
            out.write(
                f"L\t{left}\t{left_orient}\t{right}\t{right_orient}\t0M\t"
                f"SC:i:{len(samples)}\tSM:Z:{','.join(samples)}\n"
            )

        for sample, steps in paths.items():
            walk = ",".join(f"{step.segment}{step.orient}" for step in steps)
            out.write(f"P\t{gfa_name(sample)}\t{walk}\t*\n")


def node_first_positions(
    paths: dict[str, list[Step]],
    node_metadata: dict[str, dict[str, object]],
) -> dict[str, tuple[int, int]]:
    positions: dict[str, tuple[int, int]] = {}
    for steps in paths.values():
        pos = 1
        for step in steps:
            length = int(node_metadata[step.segment]["length"])
            start = pos
            end = pos + length - 1
            old = positions.get(step.segment)
            if old is None or (start, end) < old:
                positions[step.segment] = (start, end)
            pos = end + 1
    return positions


def write_tables(
    out_dir: Path,
    original_segments: dict[str, str],
    used_original_segments: set[str],
    splits: dict[tuple[str, str, int, int, str], SplitSegment],
    repeat_nodes: list[Node],
    repeat_name_by_id: dict[int, str],
    edges: dict[tuple[str, str, str, str], list[str]],
    paths: dict[str, list[Step]],
) -> None:
    node_name: dict[str, str] = {}
    with (out_dir / "hybrid_repeat_nodes.tsv").open("w", encoding="utf-8", newline="\n") as out:
        out.write("node_id\tregion\ttype\tcolumn\ttoken\tsequence_length\tsupport\tsamples\tsource_segment\n")
        for segment in sorted(used_original_segments, key=lambda value: (not value.isdigit(), int(value) if value.isdigit() else value)):
            node_name[segment] = segment
            out.write(f"{segment}\tnonrepeat\tPGGB\t.\t.\t{len(original_segments[segment])}\t.\t.\t{segment}\n")
        for split in sorted(splits.values(), key=lambda item: item.name):
            node_name[split.name] = split.name
            out.write(
                f"{split.name}\tboundary\tPGGB_SPLIT\t.\t.\t{len(split.sequence)}\t"
                f"{len(split.samples)}\t{','.join(split.samples)}\t{split.source_segment}\n"
            )
        for node in repeat_nodes:
            name = repeat_name_by_id[node.node_id]
            node_name[name] = node.name
            node_type = "RAW" if node.token.startswith("RAW:") else "MOTIF"
            out.write(
                f"{name}\trepeat\t{node_type}\t{node.column}\t{node.token}\t"
                f"{len(node.sequence)}\t{node.support}\t{','.join(node.samples)}\t.\n"
            )

    with (out_dir / "hybrid_repeat_edges.tsv").open("w", encoding="utf-8", newline="\n") as out:
        out.write("from_id\tfrom_orient\tto_id\tto_orient\tsupport\tsamples\n")
        for (left, left_orient, right, right_orient), samples in sorted(edges.items()):
            out.write(
                f"{left}\t{left_orient}\t{right}\t{right_orient}\t"
                f"{len(samples)}\t{','.join(samples)}\n"
            )

    with (out_dir / "hybrid_repeat_paths.tsv").open("w", encoding="utf-8", newline="\n") as out:
        out.write("sample\tnode_count\twalk\trepeat_walk\n")
        repeat_names = set(repeat_name_by_id.values())
        for sample, steps in paths.items():
            walk = ",".join(f"{step.segment}{step.orient}" for step in steps)
            repeat_walk = ",".join(
                f"{step.segment}{step.orient}" for step in steps if step.segment in repeat_names
            )
            out.write(f"{sample}\t{len(steps)}\t{walk}\t{repeat_walk}\n")


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Replace one repeat interval in a pggb GFA with a repeat-aware motif subgraph."
    )
    parser.add_argument("--gfa", type=Path, required=True, help="Input pggb GFA with P/W paths.")
    parser.add_argument("--out-dir", type=Path, required=True, help="Output directory.")
    parser.add_argument("--repeat-start", type=int, default=250, help="1-based inclusive path coordinate.")
    parser.add_argument("--repeat-end", type=int, default=360, help="1-based inclusive path coordinate.")
    parser.add_argument(
        "--repeat-regions",
        type=Path,
        default=None,
        help="TSV/CSV with sample,start,end columns. Overrides --repeat-start/--repeat-end.",
    )
    parser.add_argument(
        "--auto-repeat-window",
        action="store_true",
        help="Auto-detect each path repeat interval from motif-rich sequence when --repeat-regions is not provided.",
    )
    parser.add_argument(
        "--auto-min-repeat-units",
        type=int,
        default=8,
        help="Minimum motif units required for --auto-repeat-window.",
    )
    parser.add_argument(
        "--auto-max-interrupt-bp",
        type=int,
        default=6,
        help="Maximum RAW interruption length allowed inside an auto-detected repeat interval.",
    )
    parser.add_argument("--motifs", nargs="*", default=DEFAULT_MOTIFS, help="Repeat motifs to tokenize.")
    parser.add_argument(
        "--min-alt-support",
        type=float,
        default=2,
        help="Support threshold used when --filter-low-support is set.",
    )
    parser.add_argument(
        "--min-core-support",
        type=float,
        default=0.5,
        help="Core edge support cutoff for repeat_region_motif_graph.html. Fraction below 1, or absolute count.",
    )
    parser.add_argument(
        "--filter-low-support",
        action="store_true",
        help="Drop repeat nodes/edges below --min-alt-support. Off by default to preserve every path exactly.",
    )
    parser.add_argument(
        "--show-private-events",
        action="store_true",
        help="Show support=1/private repeat edges in repeat_region_motif_graph.html. They are always kept in tables.",
    )
    parser.add_argument(
        "--sort-by",
        default="total,CAG,path-pattern,sample-name",
        help="Comma-separated path track sort keys: total,CAG,CAA,GCG,GCC,path-pattern,sample-name.",
    )
    args = parser.parse_args()

    original_segments, original_paths = parse_gfa(args.gfa)
    samples = list(original_paths)
    min_alt_support = support_cutoff(args.min_alt_support, len(samples))
    min_core_support = support_cutoff(args.min_core_support, len(samples))

    original_records = dict(read_gfa_paths(args.gfa))
    intervals = resolve_repeat_intervals(
        samples=samples,
        records=original_records,
        motifs=args.motifs,
        repeat_start=args.repeat_start,
        repeat_end=args.repeat_end,
        repeat_regions=args.repeat_regions,
        auto_repeat_window=args.auto_repeat_window,
        auto_min_repeat_units=args.auto_min_repeat_units,
        auto_max_interrupt_bp=args.auto_max_interrupt_bp,
    )
    interval_values = {(interval.start, interval.end, interval.source) for interval in intervals.values()}
    if len(interval_values) == 1:
        only = next(iter(interval_values))
        repeat_label = f"{only[0]}-{only[1]} ({only[2]})"
    elif args.repeat_regions is not None:
        repeat_label = f"per-sample regions from {args.repeat_regions.name}"
    elif args.auto_repeat_window:
        repeat_label = "per-sample auto-detected"
    else:
        repeat_label = "per-sample"
    repeat_by_sample = {
        sample: original_records[sample][intervals[sample].start - 1 : intervals[sample].end]
        for sample in samples
    }

    repeat_nodes, repeat_paths, repeat_internal_edges, repeat_alignment = build_repeat_module(
        samples=samples,
        repeat_by_sample=repeat_by_sample,
        motifs=args.motifs,
        min_alt_support=min_alt_support,
        keep_low_support=not args.filter_low_support,
    )
    repeat_name_by_id = {
        node.node_id: f"RA_{node.column:03d}_{clean_name(node.token)}_{node.node_id}"
        for node in repeat_nodes
    }

    splits: dict[tuple[str, str, int, int, str], SplitSegment] = {}
    used_original_segments: set[str] = set()
    new_paths: dict[str, list[Step]] = {}

    for sample, old_steps in original_paths.items():
        new_steps: list[Step] = []
        inserted_repeat = False
        path_pos = 1
        for step in old_steps:
            source_seq = original_segments[step.segment]
            seq = oriented_sequence(source_seq, step.orient)
            seg_start = path_pos
            seg_end = path_pos + len(seq) - 1
            path_pos = seg_end + 1
            interval = intervals[sample]

            if seg_end < interval.start or seg_start > interval.end:
                used_original_segments.add(step.segment)
                new_steps.append(step)
                continue

            if seg_start < interval.start:
                keep_len = interval.start - seg_start
                kept_seq = seq[:keep_len]
                name = add_split(
                    splits,
                    step.segment,
                    step.orient,
                    seg_start,
                    interval.start - 1,
                    kept_seq,
                    sample,
                )
                new_steps.append(Step(name, "+"))

            if not inserted_repeat:
                for node_id in repeat_paths[sample]:
                    if node_id in repeat_name_by_id:
                        new_steps.append(Step(repeat_name_by_id[node_id], "+"))
                inserted_repeat = True

            if seg_end > interval.end:
                offset = interval.end - seg_start + 1
                kept_seq = seq[offset:]
                name = add_split(
                    splits,
                    step.segment,
                    step.orient,
                    interval.end + 1,
                    seg_end,
                    kept_seq,
                    sample,
                )
                new_steps.append(Step(name, "+"))

        if not inserted_repeat:
            raise SystemExit(f"Repeat interval was not found in path {sample}")
        new_paths[sample] = new_steps

    edges: dict[tuple[str, str, str, str], list[str]] = defaultdict(list)
    for sample, steps in new_paths.items():
        for left, right in zip(steps, steps[1:]):
            key = (left.segment, left.orient, right.segment, right.orient)
            edges[key].append(sample)

    args.out_dir.mkdir(parents=True, exist_ok=True)
    node_metadata = build_node_metadata(
        original_segments,
        used_original_segments,
        splits,
        repeat_nodes,
        repeat_name_by_id,
    )
    node_order = node_first_positions(new_paths, node_metadata)
    write_gfa(
        args.out_dir / "hybrid_repeat_aware_graph.gfa",
        original_segments,
        used_original_segments,
        splits,
        repeat_nodes,
        repeat_name_by_id,
        edges,
        new_paths,
        repeat_label,
        node_metadata,
        node_order,
    )
    write_tables(
        args.out_dir,
        original_segments,
        used_original_segments,
        splits,
        repeat_nodes,
        repeat_name_by_id,
        edges,
        new_paths,
    )

    copy_rows = repeat_copy_rows(samples, repeat_alignment, args.motifs)
    sorted_copy_rows = sort_copy_rows(copy_rows, args.sort_by)
    groups = group_copy_rows(sorted_copy_rows)
    write_copy_counts(args.out_dir, sorted_copy_rows, args.motifs)
    write_groups(args.out_dir, groups)
    write_repeat_intervals(args.out_dir, intervals)
    write_full_sequence_path_order(args.out_dir, new_paths, node_metadata)
    write_full_sequence_tracks_html(
        args.out_dir / "full_sequence_tracks.html",
        new_paths,
        node_metadata,
        sorted_copy_rows,
        intervals,
        repeat_label,
    )
    write_repeat_tracks_html(
        args.out_dir / "repeat_region_tracks.html",
        samples,
        repeat_alignment,
        sorted_copy_rows,
        groups,
        repeat_label,
    )
    write_repeat_motif_graph_html(
        args.out_dir / "repeat_region_motif_graph.html",
        repeat_nodes,
        repeat_internal_edges,
        min_core_support,
        min_alt_support,
        args.show_private_events,
    )
    write_overview_html(
        args.out_dir / "overview_pggb_repeat_modules.html",
        repeat_label,
        len(used_original_segments),
        len(splits),
        len(repeat_nodes),
        len(edges),
        len(new_paths),
    )

    with (args.out_dir / "hybrid_repeat_summary.txt").open("w", encoding="utf-8", newline="\n") as out:
        out.write("PGGB-preserving hybrid repeat-aware graph summary\n")
        out.write(f"source_gfa: {args.gfa}\n")
        out.write(f"repeat_region_1based: {repeat_label}\n")
        if args.repeat_regions is not None:
            out.write(f"repeat_regions_file: {args.repeat_regions}\n")
        out.write(f"auto_repeat_window: {args.auto_repeat_window}\n")
        out.write(f"samples: {len(samples)}\n")
        out.write(f"sort_by: {args.sort_by}\n")
        out.write(f"min_core_support: {min_core_support}\n")
        out.write(f"min_alt_support: {min_alt_support}\n")
        out.write(f"show_private_events: {args.show_private_events}\n")
        out.write(f"filter_low_support: {args.filter_low_support}\n")
        out.write(f"pggb_nonrepeat_nodes_kept: {len(used_original_segments)}\n")
        out.write(f"boundary_split_nodes: {len(splits)}\n")
        out.write(f"repeat_nodes: {len(repeat_nodes)}\n")
        out.write(f"low_support_repeat_nodes: {sum(1 for node in repeat_nodes if node.support < min_alt_support)}\n")
        out.write(f"edges: {len(edges)}\n")
        out.write(f"paths: {len(new_paths)}\n")
        out.write("\nDesign:\n")
        out.write("- Non-repeat nodes are original pggb S segments and keep their original segment IDs.\n")
        out.write("- Only pggb segments crossed by repeat boundaries are split into PGGB_SPLIT nodes.\n")
        out.write("- Repeat nodes use RA_* IDs and carry MT/CL/SC/SM tags for motif, repeat column, support, and samples.\n")
        out.write("- P lines describe each full sequencing path through original pggb nodes plus the repeat-aware module.\n")
        out.write("- repeat_region_tracks.html is the primary per-path comparison view.\n")
        out.write("- repeat_region_motif_graph.html shows core/alt repeat edges; private edges are hidden unless requested.\n")


if __name__ == "__main__":
    main()
