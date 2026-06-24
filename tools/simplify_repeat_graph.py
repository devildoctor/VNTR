#!/usr/bin/env python3
"""Collapse repeat-aware GFA motif runs into path-counted repeat blocks."""

from __future__ import annotations

import argparse
import csv
from collections import Counter, defaultdict
from dataclasses import dataclass, field
from pathlib import Path


@dataclass(frozen=True)
class Step:
    segment: str
    orient: str


@dataclass
class Segment:
    name: str
    sequence: str
    tags: dict[str, str]
    raw_fields: list[str]


@dataclass
class RepeatBlock:
    block_id: str
    motifs: tuple[str, ...]
    sequence: str
    source_patterns: set[tuple[str, ...]] = field(default_factory=set)
    samples: list[str] = field(default_factory=list)


def parse_tag(field: str) -> tuple[str, str] | None:
    parts = field.split(":", 2)
    if len(parts) != 3:
        return None
    return parts[0], parts[2]


def gfa_tag(key: str, tag_type: str, value: str | int) -> str:
    return f"{key}:{tag_type}:{value}"


def parse_gfa(path: Path) -> tuple[list[str], dict[str, Segment], dict[str, list[Step]]]:
    headers: list[str] = []
    segments: dict[str, Segment] = {}
    paths: dict[str, list[Step]] = {}

    with path.open("r", encoding="utf-8") as handle:
        for line in handle:
            line = line.rstrip("\n")
            if not line:
                continue
            fields = line.split("\t")
            record_type = fields[0]
            if record_type == "H":
                headers.append(line)
            elif record_type == "S" and len(fields) >= 3:
                tags = {}
                for field_value in fields[3:]:
                    parsed = parse_tag(field_value)
                    if parsed:
                        tags[parsed[0]] = parsed[1]
                segments[fields[1]] = Segment(fields[1], fields[2], tags, fields)
            elif record_type == "P" and len(fields) >= 3:
                steps: list[Step] = []
                for item in fields[2].split(","):
                    if not item:
                        continue
                    orient = item[-1]
                    if orient not in "+-":
                        raise ValueError(f"Path step lacks orientation: {item}")
                    steps.append(Step(item[:-1], orient))
                paths[fields[1]] = steps

    return headers, segments, paths


def motif_for_segment(segment: Segment) -> str:
    return segment.tags.get("MT") or segment.sequence.upper()


def is_repeat(segment: Segment | None) -> bool:
    return segment is not None and segment.tags.get("RG") == "repeat"


def block_name(index: int, motifs: tuple[str, ...]) -> str:
    counts = Counter(motifs)
    summary = "_".join(f"{motif}{counts[motif]}" for motif in sorted(counts))
    return f"RB{index:03d}_RC{len(motifs)}_{summary}"


def compress_path(
    sample: str,
    steps: list[Step],
    segments: dict[str, Segment],
    blocks_by_pattern: dict[tuple[str, ...], RepeatBlock],
    ordered_blocks: list[RepeatBlock],
) -> tuple[list[Step], list[dict[str, str]]]:
    compressed: list[Step] = []
    rows: list[dict[str, str]] = []
    block_number = 0
    index = 0

    while index < len(steps):
        step = steps[index]
        segment = segments.get(step.segment)
        if not is_repeat(segment):
            compressed.append(step)
            index += 1
            continue

        run_steps: list[Step] = []
        while index < len(steps) and is_repeat(segments.get(steps[index].segment)):
            run_steps.append(steps[index])
            index += 1

        block_number += 1
        motifs = tuple(motif_for_segment(segments[item.segment]) for item in run_steps)
        source_pattern = tuple(item.segment for item in run_steps)
        sequence = "".join(segments[item.segment].sequence for item in run_steps)
        block = blocks_by_pattern.get(motifs)
        if block is None:
            block = RepeatBlock(block_name(len(ordered_blocks) + 1, motifs), motifs, sequence)
            blocks_by_pattern[motifs] = block
            ordered_blocks.append(block)
        block.source_patterns.add(source_pattern)
        block.samples.append(sample)
        compressed.append(Step(block.block_id, "+"))

        motif_counts = Counter(motifs)
        rows.append(
            {
                "sample": sample,
                "repeat_block_order": str(block_number),
                "block_id": block.block_id,
                "repeat_units": str(len(motifs)),
                "repeat_bp": str(sum(len(motif) for motif in motifs)),
                "motif_counts": ";".join(f"{motif}={motif_counts[motif]}" for motif in sorted(motif_counts)),
                "motif_pattern": ",".join(motifs),
                "source_nodes": ",".join(source_pattern),
            }
        )

    return compressed, rows


def make_segment_line(segment: Segment) -> str:
    return "\t".join(segment.raw_fields)


def make_block_segment_line(block: RepeatBlock) -> str:
    motif_counts = Counter(block.motifs)
    tags = [
        gfa_tag("TP", "Z", "REPEAT_BLOCK"),
        gfa_tag("RG", "Z", "repeat_block"),
        gfa_tag("RC", "i", len(block.motifs)),
        gfa_tag("RB", "i", len(block.sequence)),
        gfa_tag("MC", "Z", ";".join(f"{motif}={motif_counts[motif]}" for motif in sorted(motif_counts))),
        gfa_tag("RP", "Z", ",".join(block.motifs)),
        gfa_tag("SC", "i", len(block.samples)),
        gfa_tag("SM", "Z", ",".join(block.samples)),
    ]
    return "\t".join(["S", block.block_id, block.sequence, *tags])


def path_tags(rows: list[dict[str, str]]) -> list[str]:
    if not rows:
        return []
    total_units = sum(int(row["repeat_units"]) for row in rows)
    motif_counts: Counter[str] = Counter()
    block_ids: list[str] = []
    for row in rows:
        block_ids.append(row["block_id"])
        for item in row["motif_counts"].split(";"):
            if not item:
                continue
            motif, count = item.split("=", 1)
            motif_counts[motif] += int(count)
    return [
        gfa_tag("RC", "i", total_units),
        gfa_tag("RB", "Z", ",".join(block_ids)),
        gfa_tag("MC", "Z", ";".join(f"{motif}={motif_counts[motif]}" for motif in sorted(motif_counts))),
    ]


def write_simplified_gfa(
    output_path: Path,
    headers: list[str],
    segments: dict[str, Segment],
    ordered_blocks: list[RepeatBlock],
    compressed_paths: dict[str, list[Step]],
    path_count_rows: dict[str, list[dict[str, str]]],
) -> None:
    edge_samples: dict[tuple[str, str, str, str], list[str]] = defaultdict(list)
    for sample, steps in compressed_paths.items():
        for left, right in zip(steps, steps[1:]):
            edge_samples[(left.segment, left.orient, right.segment, right.orient)].append(sample)

    repeat_ids = {name for name, segment in segments.items() if is_repeat(segment)}
    with output_path.open("w", encoding="utf-8", newline="") as handle:
        for header in headers:
            handle.write(header + "\n")
        handle.write("H\tVN:Z:1.0\tTS:Z:simplified-repeat-block-view\n")

        for segment in segments.values():
            if segment.name not in repeat_ids:
                handle.write(make_segment_line(segment) + "\n")
        for block in ordered_blocks:
            handle.write(make_block_segment_line(block) + "\n")

        for (left, left_orient, right, right_orient), samples in sorted(edge_samples.items()):
            tags = [
                gfa_tag("SC", "i", len(samples)),
                gfa_tag("SM", "Z", ",".join(samples)),
            ]
            handle.write("\t".join(["L", left, left_orient, right, right_orient, "0M", *tags]) + "\n")

        for sample, steps in compressed_paths.items():
            walk = ",".join(f"{step.segment}{step.orient}" for step in steps)
            tags = path_tags(path_count_rows.get(sample, []))
            handle.write("\t".join(["P", sample, walk, "*", *tags]) + "\n")


def write_path_counts(output_path: Path, rows: list[dict[str, str]]) -> None:
    fieldnames = [
        "sample",
        "repeat_block_order",
        "block_id",
        "repeat_units",
        "repeat_bp",
        "motif_counts",
        "motif_pattern",
        "source_nodes",
    ]
    with output_path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def write_block_alleles(output_path: Path, blocks: list[RepeatBlock]) -> None:
    fieldnames = [
        "block_id",
        "sample_count",
        "repeat_units",
        "repeat_bp",
        "motif_counts",
        "motif_pattern",
        "samples",
        "source_pattern_count",
    ]
    with output_path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        for block in blocks:
            motif_counts = Counter(block.motifs)
            writer.writerow(
                {
                    "block_id": block.block_id,
                    "sample_count": len(block.samples),
                    "repeat_units": len(block.motifs),
                    "repeat_bp": len(block.sequence),
                    "motif_counts": ";".join(f"{motif}={motif_counts[motif]}" for motif in sorted(motif_counts)),
                    "motif_pattern": ",".join(block.motifs),
                    "samples": ",".join(block.samples),
                    "source_pattern_count": len(block.source_patterns),
                }
            )


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Create a simplified repeat-block GFA and per-path repeat copy-count table."
    )
    parser.add_argument("gfa", type=Path, help="Input repeat-aware GFA.")
    parser.add_argument(
        "--out-dir",
        type=Path,
        default=None,
        help="Output directory. Defaults to the input GFA directory.",
    )
    parser.add_argument(
        "--prefix",
        default="simplified_repeat",
        help="Output filename prefix.",
    )
    args = parser.parse_args()

    out_dir = args.out_dir or args.gfa.parent
    out_dir.mkdir(parents=True, exist_ok=True)

    headers, segments, paths = parse_gfa(args.gfa)
    blocks_by_pattern: dict[tuple[str, ...], RepeatBlock] = {}
    ordered_blocks: list[RepeatBlock] = []
    compressed_paths: dict[str, list[Step]] = {}
    rows: list[dict[str, str]] = []
    rows_by_sample: dict[str, list[dict[str, str]]] = defaultdict(list)

    for sample, steps in paths.items():
        compressed, sample_rows = compress_path(sample, steps, segments, blocks_by_pattern, ordered_blocks)
        compressed_paths[sample] = compressed
        rows.extend(sample_rows)
        rows_by_sample[sample].extend(sample_rows)

    gfa_path = out_dir / f"{args.prefix}_graph.gfa"
    path_counts_path = out_dir / f"{args.prefix}_path_counts.tsv"
    alleles_path = out_dir / f"{args.prefix}_block_alleles.tsv"

    write_simplified_gfa(gfa_path, headers, segments, ordered_blocks, compressed_paths, rows_by_sample)
    write_path_counts(path_counts_path, rows)
    write_block_alleles(alleles_path, ordered_blocks)

    repeat_segment_count = sum(1 for segment in segments.values() if is_repeat(segment))
    print(f"Input segments: {len(segments)}")
    print(f"Input repeat segments: {repeat_segment_count}")
    print(f"Paths: {len(paths)}")
    print(f"Simplified repeat-block alleles: {len(ordered_blocks)}")
    print(f"Wrote: {gfa_path}")
    print(f"Wrote: {path_counts_path}")
    print(f"Wrote: {alleles_path}")


if __name__ == "__main__":
    main()
