#!/usr/bin/env python3
"""Print one sample path from a hybrid repeat-aware graph as an ordered table."""

from __future__ import annotations

import argparse
import csv
from pathlib import Path


def read_nodes(path: Path) -> dict[str, dict[str, str]]:
    with path.open("r", encoding="utf-8", newline="") as handle:
        return {row["node_id"]: row for row in csv.DictReader(handle, delimiter="\t")}


def read_paths(path: Path) -> dict[str, str]:
    with path.open("r", encoding="utf-8", newline="") as handle:
        return {row["sample"]: row["walk"] for row in csv.DictReader(handle, delimiter="\t")}


def main() -> None:
    parser = argparse.ArgumentParser(description="Inspect one sample walk in the hybrid graph.")
    parser.add_argument("--out-dir", type=Path, required=True, help="Hybrid graph output directory.")
    parser.add_argument("--sample", required=True, help="Sample/path name, for example seq1_1.0.")
    args = parser.parse_args()

    nodes = read_nodes(args.out_dir / "hybrid_repeat_nodes.tsv")
    paths = read_paths(args.out_dir / "hybrid_repeat_paths.tsv")
    if args.sample not in paths:
        choices = ", ".join(sorted(paths)[:8])
        raise SystemExit(f"Sample not found: {args.sample}. First samples: {choices}")

    print("step\tnode_id\torient\tregion\ttype\tcolumn\ttoken\tsequence_length\tsupport")
    for index, item in enumerate(paths[args.sample].split(","), start=1):
        orient = item[-1]
        node_id = item[:-1]
        info = nodes.get(node_id, {})
        print(
            "\t".join(
                [
                    str(index),
                    node_id,
                    orient,
                    info.get("region", "."),
                    info.get("type", "."),
                    info.get("column", "."),
                    info.get("token", "."),
                    info.get("sequence_length", "."),
                    info.get("support", "."),
                ]
            )
        )


if __name__ == "__main__":
    main()
