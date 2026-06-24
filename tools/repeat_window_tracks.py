#!/usr/bin/env python3
from __future__ import annotations

import argparse
import html
import json
from collections import Counter, defaultdict
from pathlib import Path

from path_overlay_graph import iter_fasta_files, read_fasta_records, sample_name, kmers_for_path
from path_overlay_tracks import color_for_kmer, find_tandem_repeats


def reference_display_name(header: str):
    fields = header.split()
    for field in fields:
        if field.startswith("chromosome:GRCh38:"):
            parts = field.split(":")
            if len(parts) >= 6:
                return f"GRCh38 chr{parts[2]}"
    first = fields[0] if fields else "reference"
    if "cdna" in header:
        return f"GRCh38 cDNA {first}"
    if "cds" in header:
        return f"GRCh38 CDS {first.split(':')[-1]}"
    return f"GRCh38 {first}"


def is_grch38_chromosome_record(header: str):
    return "chromosome:GRCh38:" in header or "dna:chromosome" in header


def select_records_for_file(records: list[tuple[str, str]], is_reference: bool):
    if not is_reference:
        return records
    genomic = [(header, seq) for header, seq in records if is_grch38_chromosome_record(header)]
    if genomic:
        return genomic
    return [(header, seq) for header, seq in records if "peptide" not in header.lower()]


def repeat_kmer_cycle(motif: str, k: int):
    if not motif or k < 1:
        return []
    source = motif * ((len(motif) + k - 1) // len(motif) + 1)
    return [source[i : i + k] for i in range(len(motif))]


def ordered_unique(items: list[str]):
    seen = set()
    out = []
    for item in items:
        if item in seen:
            continue
        seen.add(item)
        out.append(item)
    return out


def repeat_kmer_metrics(repeat_seq: str, motif: str, k: int):
    cycle = repeat_kmer_cycle(motif, k)
    observed = kmers_for_path(repeat_seq, k)
    counts = Counter(observed)
    phase_counts = Counter(i % max(1, len(motif)) for i in range(len(observed)))
    cycle_consistent = bool(cycle) and all(km == cycle[i % len(cycle)] for i, km in enumerate(observed))
    if not observed:
        status = "no_kmers"
    elif cycle_consistent:
        status = "cycle_consistent"
    else:
        status = "cycle_break"
    return {
        "repeatKmerCycle": cycle,
        "repeatKmerObserved": ordered_unique(observed),
        "repeatKmerCounts": counts,
        "phaseCounts": phase_counts,
        "cycleConsistent": cycle_consistent,
        "cycleStatus": status,
    }


def repeat_context_flags(seq_len: int, repeat: dict, repeats: list[dict], repeat_index: int, min_repeats: int):
    flags = []
    if repeat["copies"] == min_repeats:
        flags.append("at_min_repeat_threshold")
    if repeat["start"] == 0:
        flags.append("left_sequence_edge")
    if repeat["end"] == seq_len:
        flags.append("right_sequence_edge")
    for other_index, other in enumerate(repeats):
        if other_index == repeat_index:
            continue
        distance = max(0, max(other["start"], repeat["start"]) - min(other["end"], repeat["end"]))
        if other["motif"] == repeat["motif"] and distance <= repeat["motifLength"] * 3:
            flags.append("nearby_same_motif_unit")
        if other["start"] < repeat["end"] and repeat["start"] < other["end"]:
            flags.append("overlapping_repeat_call")
    return sorted(set(flags))


def build_repeat_windows(
    files: list[Path],
    k: int,
    motif_lengths: list[int],
    min_repeats: int,
    flank: int,
    reference_files: set[Path] | None = None,
):
    windows = []
    kmer_support: dict[str, int] = {}
    reference_files = reference_files or set()
    for fasta in files:
        is_reference = fasta.resolve() in reference_files
        records = select_records_for_file(list(read_fasta_records(fasta)), is_reference)
        multi = len(records) > 1
        for header, seq in records:
            pname = reference_display_name(header) if is_reference else sample_name(fasta, header, multi)
            repeats = find_tandem_repeats(seq.upper(), motif_lengths, min_repeats)
            for idx, repeat in enumerate(repeats, 1):
                flags = repeat_context_flags(len(seq), repeat, repeats, idx - 1, min_repeats)
                wstart = max(0, repeat["start"] - flank)
                wend = min(len(seq), repeat["end"] + flank)
                window_seq = seq[wstart:wend].upper()
                kpath = kmers_for_path(window_seq, k)
                if len(kpath) < 2:
                    continue
                metrics = repeat_kmer_metrics(repeat["sequence"], repeat["motif"], k)
                for km in set(kpath):
                    kmer_support[km] = kmer_support.get(km, 0) + 1
                windows.append(
                    {
                        "id": f"{pname}#R{idx:03d}",
                        "path": pname,
                        "file": str(fasta),
                        "header": header,
                        "sourceRole": "GRCh38_reference" if is_reference else "sample",
                        "isReference": is_reference,
                        "seqLength": len(seq),
                        "repeatOrderInPath": idx,
                        "repeatCountInPath": len(repeats),
                        "sameMotifCountInPath": sum(1 for r in repeats if r["motif"] == repeat["motif"]),
                        "multiRepeatUnits": len(repeats) > 1,
                        "qualityFlags": flags,
                        "windowStart": wstart,
                        "windowEnd": wend,
                        "repeatStart": repeat["start"],
                        "repeatEnd": repeat["end"],
                        "motif": repeat["motif"],
                        "motifLength": repeat["motifLength"],
                        "copies": repeat["copies"],
                        "repeatSeq": repeat["sequence"],
                        "repeatKmerCycle": metrics["repeatKmerCycle"],
                        "repeatKmerObserved": metrics["repeatKmerObserved"],
                        "repeatKmerCounts": dict(metrics["repeatKmerCounts"]),
                        "phaseCounts": dict(metrics["phaseCounts"]),
                        "cycleConsistent": metrics["cycleConsistent"],
                        "cycleStatus": metrics["cycleStatus"],
                        "leftFlankLength": repeat["start"] - wstart,
                        "rightFlankLength": wend - repeat["end"],
                        "leftBoundarySeq": seq[max(wstart, repeat["start"] - 12) : repeat["start"]].upper(),
                        "rightBoundarySeq": seq[repeat["end"] : min(wend, repeat["end"] + 12)].upper(),
                        "kmers": kpath,
                    }
                )
    return windows, kmer_support


def write_table(windows, out_path: Path):
    with out_path.open("w", encoding="utf-8") as w:
        w.write(
            "window_id\tpath_name\tsource_role\tis_reference\trepeat_order_in_path\t"
            "repeat_count_in_path\tsame_motif_count_in_path\tmulti_repeat_units\t"
            "quality_flags\tmotif\tcopies\trepeat_start\trepeat_end\t"
            "window_start\twindow_end\twindow_length\trepeat_length\tmotif_length\t"
            "repeat_kmer_cycle_length\trepeat_kmer_cycle\trepeat_kmer_observed\t"
            "repeat_kmer_counts\tphase_counts\tcycle_status\tcycle_consistent\t"
            "left_flank_length\tright_flank_length\tleft_boundary_seq\tright_boundary_seq\t"
            "repeat_sequence\n"
        )
        for item in windows:
            cycle = ",".join(item["repeatKmerCycle"])
            observed = ",".join(item["repeatKmerObserved"])
            kmer_counts = ";".join(f"{km}:{item['repeatKmerCounts'][km]}" for km in sorted(item["repeatKmerCounts"]))
            phase_counts = ";".join(f"{phase}:{item['phaseCounts'][phase]}" for phase in sorted(item["phaseCounts"]))
            w.write(
                f"{item['id']}\t{item['path']}\t{item['sourceRole']}\t"
                f"{str(item['isReference']).lower()}\t{item['repeatOrderInPath']}\t"
                f"{item['repeatCountInPath']}\t{item['sameMotifCountInPath']}\t"
                f"{str(item['multiRepeatUnits']).lower()}\t{';'.join(item['qualityFlags'])}\t"
                f"{item['motif']}\t{item['copies']}\t"
                f"{item['repeatStart']}\t{item['repeatEnd']}\t"
                f"{item['windowStart']}\t{item['windowEnd']}\t"
                f"{item['windowEnd'] - item['windowStart']}\t"
                f"{item['repeatEnd'] - item['repeatStart']}\t{item['motifLength']}\t"
                f"{len(item['repeatKmerCycle'])}\t{cycle}\t{observed}\t"
                f"{kmer_counts}\t{phase_counts}\t{item['cycleStatus']}\t"
                f"{str(item['cycleConsistent']).lower()}\t{item['leftFlankLength']}\t"
                f"{item['rightFlankLength']}\t{item['leftBoundarySeq']}\t{item['rightBoundarySeq']}\t"
                f"{item['repeatSeq']}\n"
            )


def write_summary_tables(windows, motif_path: Path, path_path: Path):
    motif_groups: dict[str, list[dict]] = defaultdict(list)
    path_groups: dict[str, list[dict]] = defaultdict(list)
    for item in windows:
        motif_groups[item["motif"]].append(item)
        path_groups[item["path"]].append(item)

    with motif_path.open("w", encoding="utf-8") as w:
        w.write(
            "motif\twindows\treference_windows\tsample_windows\tpaths\ttotal_copies\t"
            "min_copies\tmax_copies\tmean_copies\ttotal_repeat_bp\tmin_repeat_bp\t"
            "max_repeat_bp\tmean_repeat_bp\tcycle_statuses\tflagged_windows\tquality_flags\tkmer_cycle\n"
        )
        for motif in sorted(motif_groups):
            items = motif_groups[motif]
            copies = [int(x["copies"]) for x in items]
            lengths = [x["repeatEnd"] - x["repeatStart"] for x in items]
            statuses = Counter(x["cycleStatus"] for x in items)
            flags = Counter(flag for x in items for flag in x["qualityFlags"])
            cycle = ",".join(items[0]["repeatKmerCycle"])
            w.write(
                f"{motif}\t{len(items)}\t{sum(1 for x in items if x['isReference'])}\t"
                f"{sum(1 for x in items if not x['isReference'])}\t"
                f"{len(set(x['path'] for x in items))}\t{sum(copies)}\t"
                f"{min(copies)}\t{max(copies)}\t{sum(copies) / len(copies):.2f}\t"
                f"{sum(lengths)}\t{min(lengths)}\t{max(lengths)}\t{sum(lengths) / len(lengths):.2f}\t"
                f"{';'.join(f'{k}:{v}' for k, v in sorted(statuses.items()))}\t"
                f"{sum(1 for x in items if x['qualityFlags'])}\t"
                f"{';'.join(f'{k}:{v}' for k, v in sorted(flags.items()))}\t{cycle}\n"
            )

    with path_path.open("w", encoding="utf-8") as w:
        w.write(
            "path_name\tsource_role\tis_reference\twindows\tmotifs\tmotif_counts\t"
            "total_copies\tmax_copies\tlongest_motif\tlongest_repeat_bp\t"
            "longest_window_id\tflagged_windows\tquality_flags\tcycle_break_windows\n"
        )
        for pname in sorted(path_groups):
            items = path_groups[pname]
            motif_counts = Counter(x["motif"] for x in items)
            flags = Counter(flag for x in items for flag in x["qualityFlags"])
            longest = max(items, key=lambda x: (x["repeatEnd"] - x["repeatStart"], x["copies"], x["motif"]))
            cycle_breaks = [x["id"] for x in items if x["cycleStatus"] != "cycle_consistent"]
            w.write(
                f"{pname}\t{items[0]['sourceRole']}\t{str(items[0]['isReference']).lower()}\t"
                f"{len(items)}\t{len(motif_counts)}\t"
                f"{';'.join(f'{k}:{v}' for k, v in sorted(motif_counts.items()))}\t"
                f"{sum(int(x['copies']) for x in items)}\t{max(int(x['copies']) for x in items)}\t"
                f"{longest['motif']}\t{longest['repeatEnd'] - longest['repeatStart']}\t"
                f"{longest['id']}\t{sum(1 for x in items if x['qualityFlags'])}\t"
                f"{';'.join(f'{k}:{v}' for k, v in sorted(flags.items()))}\t{','.join(cycle_breaks)}\n"
            )


def write_snarl_like_tables(windows, snarl_path: Path, chain_path: Path):
    by_path: dict[str, list[dict]] = defaultdict(list)
    for item in windows:
        by_path[item["path"]].append(item)

    chain_rows = []
    snarl_rows = []
    for pname in sorted(by_path):
        items = sorted(by_path[pname], key=lambda x: (x["repeatStart"], x["repeatEnd"], x["motif"]))
        current = []
        chain_index = 0

        def flush_chain():
            nonlocal chain_index, current
            if not current:
                return
            chain_index += 1
            cid = f"{pname}#C{chain_index:03d}"
            start = min(x["repeatStart"] for x in current)
            end = max(x["repeatEnd"] for x in current)
            motifs = Counter(x["motif"] for x in current)
            flags = Counter(flag for x in current for flag in x["qualityFlags"])
            chain_rows.append(
                {
                    "chain_id": cid,
                    "path": pname,
                    "source_role": current[0]["sourceRole"],
                    "is_reference": current[0]["isReference"],
                    "start": start,
                    "end": end,
                    "length": end - start,
                    "snarls": len(current),
                    "motif_counts": ";".join(f"{k}:{v}" for k, v in sorted(motifs.items())),
                    "max_copies": max(int(x["copies"]) for x in current),
                    "quality_flags": ";".join(f"{k}:{v}" for k, v in sorted(flags.items())),
                }
            )
            for snarl_index, item in enumerate(current, 1):
                snarl_rows.append(
                    {
                        "snarl_id": f"{cid}#S{snarl_index:03d}",
                        "chain_id": cid,
                        "window_id": item["id"],
                        "path": pname,
                        "source_role": item["sourceRole"],
                        "is_reference": item["isReference"],
                        "left_bound": item["repeatStart"],
                        "right_bound": item["repeatEnd"],
                        "length": item["repeatEnd"] - item["repeatStart"],
                        "motif": item["motif"],
                        "copies": item["copies"],
                        "kmer_cycle": ",".join(item["repeatKmerCycle"]),
                        "left_boundary_seq": item["leftBoundarySeq"],
                        "right_boundary_seq": item["rightBoundarySeq"],
                        "quality_flags": ";".join(item["qualityFlags"]),
                    }
                )
            current = []

        for item in items:
            if not current:
                current = [item]
                continue
            prev = current[-1]
            max_gap = max(30, int(prev["motifLength"]) * 3, int(item["motifLength"]) * 3)
            same_region = item["repeatStart"] <= prev["repeatEnd"] + max_gap
            if same_region:
                current.append(item)
            else:
                flush_chain()
                current = [item]
        flush_chain()

    with snarl_path.open("w", encoding="utf-8") as w:
        fields = [
            "snarl_id",
            "chain_id",
            "window_id",
            "path",
            "source_role",
            "is_reference",
            "left_bound",
            "right_bound",
            "length",
            "motif",
            "copies",
            "kmer_cycle",
            "left_boundary_seq",
            "right_boundary_seq",
            "quality_flags",
        ]
        w.write("\t".join(fields) + "\n")
        for row in snarl_rows:
            w.write("\t".join(str(row[field]).lower() if isinstance(row[field], bool) else str(row[field]) for field in fields) + "\n")

    with chain_path.open("w", encoding="utf-8") as w:
        fields = [
            "chain_id",
            "path",
            "source_role",
            "is_reference",
            "start",
            "end",
            "length",
            "snarls",
            "motif_counts",
            "max_copies",
            "quality_flags",
        ]
        w.write("\t".join(fields) + "\n")
        for row in chain_rows:
            w.write("\t".join(str(row[field]).lower() if isinstance(row[field], bool) else str(row[field]) for field in fields) + "\n")


def write_html(windows, kmer_support, out_path: Path, title: str, k: int, step_x: int, row_h: int):
    max_steps = max(len(x["kmers"]) for x in windows) if windows else 1
    width = max(1200, 230 + max_steps * step_x)
    height = max(720, 80 + len(windows) * row_h)

    kmers = sorted(kmer_support)
    kid = {km: i for i, km in enumerate(kmers)}
    payload = {
        "k": k,
        "stepX": step_x,
        "rowH": row_h,
        "width": width,
        "height": height,
        "kmers": [
            {"id": kid[km], "seq": km, "support": kmer_support[km], "color": color_for_kmer(km)}
            for km in kmers
        ],
        "windows": [
            {
                **{key: value for key, value in item.items() if key != "kmers"},
                "kmers": [kid[km] for km in item["kmers"]],
            }
            for item in windows
        ],
    }
    data = json.dumps(payload, ensure_ascii=False, separators=(",", ":"))
    title_escaped = html.escape(title)

    html_text = f"""<!doctype html>
<html>
<head>
  <meta charset="utf-8">
  <title>{title_escaped}</title>
  <style>
    body {{ margin: 0; font-family: Arial, sans-serif; color: #1f2937; background: #f8fafc; }}
    header {{ position: sticky; top: 0; z-index: 5; background: white; border-bottom: 1px solid #d1d5db; padding: 12px 14px; }}
    h1 {{ margin: 0 0 8px; font-size: 18px; }}
    .controls {{ display: flex; gap: 10px; flex-wrap: wrap; align-items: center; }}
    input, select, button {{ height: 30px; font-size: 13px; }}
    button {{ border: 1px solid #9ca3af; background: white; border-radius: 4px; cursor: pointer; }}
    #viewport {{ height: calc(100vh - 86px); overflow: auto; cursor: grab; background: #f3f4f6; }}
    #viewport.dragging {{ cursor: grabbing; }}
    svg {{ background: #fbfbf8; transform-origin: 0 0; }}
    .track-line {{ stroke: #cbd5e1; stroke-width: 2; fill: none; }}
    .reference-band {{ fill: #dbeafe; opacity: .42; pointer-events: none; }}
    .window-label {{ font-size: 11px; fill: #374151; dominant-baseline: middle; }}
    .kmer-dot {{ stroke: white; stroke-width: .8; cursor: pointer; }}
    .repeat-box {{ fill: #fde047; opacity: .18; stroke: #ca8a04; stroke-width: 1.1; cursor: pointer; }}
    .repeat-segment {{ opacity: .86; stroke: white; stroke-width: .25; cursor: pointer; }}
    .repeat-boundary {{ stroke: #7c2d12; stroke-width: 2.4; pointer-events: none; }}
    .repeat-bracket {{ stroke: #7c2d12; stroke-width: 1.7; pointer-events: none; }}
    .repeat-box.active, .repeat-segment.active, .kmer-dot.active {{ stroke: #111827; stroke-width: 2.4; }}
    .phase-label {{ fill: #475569; font-size: 9px; text-anchor: middle; pointer-events: none; }}
    .hidden {{ display: none; }}
    .badge {{ display: inline-block; padding: 2px 8px; margin-right: 6px; border-radius: 12px; background: #eef2ff; }}
    #details {{ position: fixed; right: 14px; bottom: 14px; width: 390px; max-height: 42vh; overflow: auto; background: white; border: 1px solid #d1d5db; box-shadow: 0 12px 30px rgba(15,23,42,.16); padding: 10px; font-size: 12px; }}
    .legend {{ display: flex; gap: 8px; flex-wrap: wrap; margin-top: 8px; align-items: center; }}
    .legend-item {{ display: inline-flex; gap: 4px; align-items: center; }}
    .swatch {{ width: 12px; height: 12px; border-radius: 2px; border: 1px solid rgba(15,23,42,.22); display: inline-block; }}
    code {{ font-family: Consolas, monospace; word-break: break-all; }}
  </style>
</head>
<body>
<header>
  <h1>{title_escaped}</h1>
  <div class="controls">
    <span id="stats"></span>
    <label>查找 <input id="search" placeholder="样本、motif、k-mer、边界"></label>
    <label>重复单元 <select id="motifFilter"></select></label>
    <label>参考 <select id="referenceFilter"><option value="">全部</option><option value="reference">仅参考</option><option value="sample">仅样本</option></select></label>
    <label>最小 copies <input id="minCopies" type="number" min="0" step="1" placeholder="0" style="width:64px"></label>
    <label>状态 <select id="statusFilter"><option value="">全部</option><option value="cycle_consistent">周期一致</option><option value="cycle_break">周期中断</option><option value="no_kmers">无 k-mer</option></select></label>
    <label>排序 <select id="sortMode"><option value="input">输入顺序</option><option value="motif">重复单元</option><option value="copies">copies</option><option value="length">重复长度</option><option value="path">样本/路径</option></select></label>
    <label>重复区颜色 <select id="colorMode"><option value="kmer">k-mer</option><option value="phase">motif 相位</option></select></label>
    <label><input id="showDots" type="checkbox" checked> k-mer 点</label>
    <label><input id="showLabels" type="checkbox" checked> 行标签</label>
    <label><input id="showPhaseLabels" type="checkbox" checked> 相位数字</label>
    <button id="firstMatch">首个匹配</button>
    <button id="clearFilters">清空筛选</button>
    <button id="zoomIn">放大</button>
    <button id="zoomOut">缩小</button>
    <button id="reset">重置视图</button>
  </div>
</header>
<div id="viewport">
  <svg id="svg" width="{width}" height="{height}" viewBox="0 0 {width} {height}">
    <g id="content"></g>
  </svg>
</div>
<div id="details">每一行是一个串联重复窗口。滚轮上下浏览全部数据；按住 Ctrl 再滚轮缩放。</div>
<script>
const DATA = {data};
const kmers = new Map(DATA.kmers.map(k => [k.id, k]));
const windowById = new Map(DATA.windows.map(w => [w.id, w]));
const viewport = document.getElementById('viewport');
const svg = document.getElementById('svg');
const content = document.getElementById('content');
const details = document.getElementById('details');
const PHASE_COLORS = ['#2563eb', '#d9480f', '#059669', '#7c3aed', '#0891b2', '#db2777'];
const STATUS_LABELS = {{cycle_consistent: '周期一致', cycle_break: '周期中断', no_kmers: '无 k-mer'}};
const FLAG_LABELS = {{
  at_min_repeat_threshold: '刚好达到最小重复阈值',
  nearby_same_motif_unit: '附近存在同 motif 重复单元',
  overlapping_repeat_call: '与其他 repeat call 重叠',
  left_sequence_edge: '位于序列左端边界',
  right_sequence_edge: '位于序列右端边界'
}};
let scale = 1, tx = 0, ty = 0;
let currentRows = [];
function updateStats(visibleCount = DATA.windows.length) {{
  document.getElementById('stats').innerHTML =
    `<span class="badge">k: ${{DATA.k}}</span><span class="badge">显示: ${{visibleCount}}/${{DATA.windows.length}}</span><span class="badge">唯一 k-mer: ${{DATA.kmers.length}}</span><span class="badge">画布宽度: ${{DATA.width}}</span>`;
}}
function make(tag, attrs = {{}}, text = '') {{
  const el = document.createElementNS('http://www.w3.org/2000/svg', tag);
  for (const [k, v] of Object.entries(attrs)) el.setAttribute(k, v);
  if (text) el.textContent = text;
  return el;
}}
function applyTransform() {{ svg.style.transform = `translate(${{tx}}px, ${{ty}}px) scale(${{scale}})`; }}
function fillMotifFilter() {{
  const motifs = [...new Set(DATA.windows.map(w => w.motif))].sort();
  const sel = document.getElementById('motifFilter');
  sel.innerHTML = '<option value="">全部 motif</option>';
  for (const motif of motifs) {{
    const count = DATA.windows.filter(w => w.motif === motif).length;
    const opt = document.createElement('option');
    opt.value = motif;
    opt.textContent = `${{motif}} (${{count}})`;
    sel.appendChild(opt);
  }}
}}
function visibleWindows() {{
  const motif = document.getElementById('motifFilter').value;
  const refMode = document.getElementById('referenceFilter').value;
  const sort = document.getElementById('sortMode').value;
  const query = document.getElementById('search').value.trim().toUpperCase();
  const minCopies = Number(document.getElementById('minCopies').value || 0);
  const status = document.getElementById('statusFilter').value;
  const rows = DATA.windows.filter(w =>
    (!motif || w.motif === motif) &&
    (!refMode || (refMode === 'reference' ? w.isReference : !w.isReference)) &&
    (!status || w.cycleStatus === status) &&
    Number(w.copies) >= minCopies &&
    (!query || windowMatchesQuery(w, query))
  );
  if (sort === 'motif') rows.sort((a, b) => a.motif.localeCompare(b.motif) || b.copies - a.copies || a.id.localeCompare(b.id));
  else if (sort === 'copies') rows.sort((a, b) => b.copies - a.copies || a.motif.localeCompare(b.motif) || a.id.localeCompare(b.id));
  else if (sort === 'length') rows.sort((a, b) => (b.repeatEnd - b.repeatStart) - (a.repeatEnd - a.repeatStart) || a.id.localeCompare(b.id));
  else if (sort === 'path') rows.sort((a, b) => a.path.localeCompare(b.path) || a.repeatStart - b.repeatStart);
  return rows;
}}
function windowMatchesQuery(w, query) {{
  const fields = [w.id, w.path, w.header, w.motif, w.repeatSeq, w.leftBoundarySeq, w.rightBoundarySeq, cycleText(w)].filter(Boolean);
  if (fields.some(x => String(x).toUpperCase().includes(query))) return true;
  return w.kmers.some(id => {{
    const km = kmers.get(id);
    return km && km.seq.includes(query);
  }});
}}
function resizeCanvas(rowCount) {{
  const height = Math.max(720, 80 + rowCount * DATA.rowH);
  svg.setAttribute('height', height);
  svg.setAttribute('viewBox', `0 0 ${{DATA.width}} ${{height}}`);
}}
function repeatKmerStart(w) {{ return Math.max(0, w.repeatStart - w.windowStart); }}
function repeatKmerEnd(w) {{ return Math.min(w.kmers.length, w.repeatEnd - w.windowStart - DATA.k + 1); }}
function repeatSpanStart(w) {{ return repeatKmerStart(w); }}
function repeatSpanEnd(w) {{ return Math.max(repeatSpanStart(w) + 1, repeatKmerEnd(w)); }}
function colorMode() {{ return document.getElementById('colorMode').value; }}
function phaseForPosition(w, pos) {{ return Math.max(0, (pos - w.repeatStart) % Math.max(1, w.motif.length)); }}
function phaseColor(phase) {{ return PHASE_COLORS[phase % PHASE_COLORS.length]; }}
function segmentColor(w, km, pos) {{ return colorMode() === 'phase' ? phaseColor(phaseForPosition(w, pos)) : km.color; }}
function repeatKmers(w) {{
  const seen = new Set();
  const out = [];
  for (let j = repeatKmerStart(w); j < repeatKmerEnd(w); j++) {{
    const km = kmers.get(w.kmers[j]);
    if (!km || seen.has(km.seq)) continue;
    seen.add(km.seq);
    out.push(km);
  }}
  return out;
}}
function repeatLegend(w) {{
  if (colorMode() === 'phase') {{
    const items = [...w.motif].map((base, phase) => `<span class="legend-item"><span class="swatch" style="background:${{phaseColor(phase)}}"></span><code>${{phase}}:${{base}}</code></span>`);
    return `<div class="legend"><b>motif 相位</b>${{items.join('')}}</div>`;
  }}
  const items = repeatKmers(w).map(km => `<span class="legend-item"><span class="swatch" style="background:${{km.color}}"></span><code>${{km.seq}}</code></span>`);
  return items.length ? `<div class="legend"><b>repeat k-mer</b>${{items.join('')}}</div>` : '';
}}
function cycleText(w) {{ return (w.repeatKmerCycle || []).join(' -> '); }}
function cycleLegend(w) {{
  return w.repeatKmerCycle && w.repeatKmerCycle.length ? `<br>k-mer 周期: <code>${{cycleText(w)}}</code>` : '';
}}
function sourceLabel(w) {{ return w.isReference ? 'GRCh38 参考' : '样本'; }}
function statusLabel(status) {{ return STATUS_LABELS[status] || status; }}
function flagLabels(flags) {{
  return flags && flags.length ? flags.map(flag => FLAG_LABELS[flag] || flag).join('; ') : '无';
}}
function refreshSegmentColors() {{
  document.querySelectorAll('.repeat-segment').forEach(seg => {{
    const w = windowById.get(seg.dataset.window);
    const km = kmers.get(Number(seg.dataset.kmerId));
    if (!w || !km) return;
    seg.setAttribute('fill', segmentColor(w, km, Number(seg.dataset.pos)));
  }});
  details.innerHTML = `重复区颜色模式: <b>${{colorMode() === 'phase' ? 'motif 相位' : 'k-mer'}}</b>。点击重复窗口可查看图例。`;
}}
function showWindow(w) {{
  document.querySelectorAll('.active').forEach(e => e.classList.remove('active'));
  document.querySelectorAll(`[data-window="${{w.id}}"]`).forEach(e => e.classList.add('active'));
  details.innerHTML = `<b>${{w.id}}</b><br>来源: ${{sourceLabel(w)}}<br>路径: ${{w.path}}<br>motif: <code>${{w.motif}}</code><br>copies: ${{w.copies}}<br>repeat: ${{w.repeatStart}}-${{w.repeatEnd}}<br>窗口: ${{w.windowStart}}-${{w.windowEnd}}<br>本路径 repeat: ${{w.repeatOrderInPath}}/${{w.repeatCountInPath}}<br>状态: ${{statusLabel(w.cycleStatus)}}<br>复核标记: ${{flagLabels(w.qualityFlags)}}${{cycleLegend(w)}}<br>左边界: <code>${{w.leftBoundarySeq}}</code><br>右边界: <code>${{w.rightBoundarySeq}}</code><br><code>${{w.repeatSeq}}</code>${{repeatLegend(w)}}`;
}}
function showRepeatKmer(w, km, pos) {{
  showWindow(w);
  document.querySelectorAll(`[data-window="${{w.id}}"][data-repeat-kmer="${{km.seq}}"]`).forEach(e => e.classList.add('active'));
  details.innerHTML = `<b>${{w.id}}</b><br>位置: ${{pos}}<br>k-mer: <code>${{km.seq}}</code><br>相位: ${{phaseForPosition(w, pos)}}<br>motif: <code>${{w.motif}}</code><br>repeat: ${{w.repeatStart}}-${{w.repeatEnd}}${{cycleLegend(w)}}${{repeatLegend(w)}}`;
}}
function draw() {{
  content.innerHTML = '';
  const rows = visibleWindows();
  currentRows = rows;
  resizeCanvas(rows.length);
  updateStats(rows.length);
  for (let i = 0; i < rows.length; i++) {{
    const w = rows[i];
    const y = 50 + i * DATA.rowH;
    if (w.isReference) {{
      content.appendChild(make('rect', {{x: 0, y: y - DATA.rowH * .55, width: DATA.width, height: DATA.rowH * 1.1, class: 'reference-band'}}));
    }}
    if (document.getElementById('showLabels').checked) {{
      const prefix = w.isReference ? '[参考] ' : '';
      content.appendChild(make('text', {{x: 10, y, class: 'window-label'}}, `${{prefix}}${{w.id}} ${{w.motif}}x${{w.copies}}`));
    }}
    const line = make('line', {{x1: 210, y1: y, x2: 210 + w.kmers.length * DATA.stepX, y2: y, class: 'track-line'}});
    content.appendChild(line);
    const repeatX = 210 + repeatSpanStart(w) * DATA.stepX;
    const repeatW = Math.max(4, (repeatSpanEnd(w) - repeatSpanStart(w)) * DATA.stepX);
    const box = make('rect', {{x: repeatX, y: y - DATA.rowH * .42, width: repeatW, height: DATA.rowH * .84, class: 'repeat-box', 'data-window': w.id, 'data-motif': w.motif}});
    box.addEventListener('click', () => showWindow(w));
    content.appendChild(box);
    const boundaryTop = y - DATA.rowH * .56;
    const boundaryBottom = y + DATA.rowH * .56;
    content.appendChild(make('line', {{x1: repeatX, y1: boundaryTop, x2: repeatX, y2: boundaryBottom, class: 'repeat-boundary'}}));
    content.appendChild(make('line', {{x1: repeatX + repeatW, y1: boundaryTop, x2: repeatX + repeatW, y2: boundaryBottom, class: 'repeat-boundary'}}));
    content.appendChild(make('line', {{x1: repeatX, y1: boundaryTop, x2: repeatX + repeatW, y2: boundaryTop, class: 'repeat-bracket'}}));
    content.appendChild(make('line', {{x1: repeatX, y1: boundaryBottom, x2: repeatX + repeatW, y2: boundaryBottom, class: 'repeat-bracket'}}));
    for (let j = repeatKmerStart(w); j < repeatKmerEnd(w); j++) {{
      const km = kmers.get(w.kmers[j]);
      if (!km) continue;
      const pos = w.windowStart + j;
      const phase = phaseForPosition(w, pos);
      const seg = make('rect', {{x: 210 + j * DATA.stepX, y: y - DATA.rowH * .29, width: Math.max(1, DATA.stepX), height: DATA.rowH * .58, fill: segmentColor(w, km, pos), class: 'repeat-segment', 'data-window': w.id, 'data-motif': w.motif, 'data-repeat-kmer': km.seq, 'data-kmer-id': km.id, 'data-pos': pos, 'data-phase': phase}});
      seg.appendChild(make('title', {{}}, `${{w.id}}\\nposition: ${{pos}}\\nphase: ${{phase}}\\nrepeat k-mer: ${{km.seq}}`));
      seg.addEventListener('click', () => showRepeatKmer(w, km, pos));
      content.appendChild(seg);
      if (document.getElementById('showPhaseLabels').checked && DATA.stepX >= 10 && DATA.rowH >= 18) {{
        content.appendChild(make('text', {{x: 210 + j * DATA.stepX + DATA.stepX / 2, y: y - DATA.rowH * .38, class: 'phase-label'}}, String(phase)));
      }}
    }}
    if (document.getElementById('showDots').checked) {{
      for (let j = 0; j < w.kmers.length; j++) {{
        const km = kmers.get(w.kmers[j]);
        const dot = make('circle', {{cx: 210 + j * DATA.stepX, cy: y, r: 3, fill: km.color, class: 'kmer-dot', 'data-window': w.id, 'data-kmer': km.seq}});
        dot.appendChild(make('title', {{}}, `${{w.id}}\\nposition: ${{w.windowStart + j}}\\nk-mer: ${{km.seq}}`));
        dot.addEventListener('click', () => {{ showWindow(w); dot.classList.add('active'); }});
        content.appendChild(dot);
      }}
    }}
  }}
}}
function redrawFromControls() {{
  draw();
  details.innerHTML = `当前显示 ${{visibleWindows().length}} 个重复窗口。`;
}}
function focusFirstMatch() {{
  draw();
  if (!currentRows.length) {{
    details.innerHTML = '<b>没有匹配的窗口</b>';
    return;
  }}
  scale = Math.max(scale, 1);
  tx = 0;
  ty = 20 - 50 * scale;
  applyTransform();
  showWindow(currentRows[0]);
}}
function clearFilters() {{
  document.getElementById('search').value = '';
  document.getElementById('motifFilter').value = '';
  document.getElementById('referenceFilter').value = '';
  document.getElementById('minCopies').value = '';
  document.getElementById('statusFilter').value = '';
  document.getElementById('sortMode').value = 'input';
  draw();
  details.innerHTML = `已显示全部 ${{DATA.windows.length}} 个重复窗口。`;
}}
let dragging=false,sx=0,sy=0,ox=0,oy=0;
viewport.addEventListener('mousedown', e => {{ dragging=true; sx=e.clientX; sy=e.clientY; ox=tx; oy=ty; viewport.classList.add('dragging'); }});
window.addEventListener('mouseup', () => {{ dragging=false; viewport.classList.remove('dragging'); }});
window.addEventListener('mousemove', e => {{ if(!dragging) return; tx=ox+e.clientX-sx; ty=oy+e.clientY-sy; applyTransform(); }});
viewport.addEventListener('wheel', e => {{
  if (!e.ctrlKey) return;
  e.preventDefault();
  scale=Math.max(.08, Math.min(5, scale*(e.deltaY<0?1.12:.89)));
  applyTransform();
}}, {{passive:false}});
document.getElementById('zoomIn').onclick = () => {{ scale *= 1.2; applyTransform(); }};
document.getElementById('zoomOut').onclick = () => {{ scale *= .8; applyTransform(); }};
document.getElementById('reset').onclick = () => {{ scale=1; tx=0; ty=0; applyTransform(); }};
document.getElementById('search').onchange = redrawFromControls;
document.getElementById('search').addEventListener('keydown', e => {{ if (e.key === 'Enter') focusFirstMatch(); }});
document.getElementById('minCopies').onchange = redrawFromControls;
document.getElementById('statusFilter').onchange = redrawFromControls;
document.getElementById('colorMode').onchange = refreshSegmentColors;
document.getElementById('motifFilter').onchange = redrawFromControls;
document.getElementById('referenceFilter').onchange = redrawFromControls;
document.getElementById('sortMode').onchange = redrawFromControls;
document.getElementById('showDots').onchange = redrawFromControls;
document.getElementById('showLabels').onchange = redrawFromControls;
document.getElementById('showPhaseLabels').onchange = redrawFromControls;
document.getElementById('firstMatch').onclick = focusFirstMatch;
document.getElementById('clearFilters').onclick = clearFilters;
fillMotifFilter();
draw();
applyTransform();
</script>
</body>
</html>"""
    out_path.write_text(html_text, encoding="utf-8")


def main():
    parser = argparse.ArgumentParser(description="Show only tandem-repeat windows plus flanks.")
    parser.add_argument("inputs", nargs="+", type=Path)
    parser.add_argument("--reference", nargs="*", type=Path, default=[], help="reference FASTA files to include and mark, e.g. GRCh38 IRF2BPL")
    parser.add_argument("-k", type=int, default=3)
    parser.add_argument("-o", "--out-dir", type=Path, default=Path("repeat_window_tracks_out"))
    parser.add_argument("--prefix", default="repeat_windows")
    parser.add_argument("--recursive", action="store_true")
    parser.add_argument("--motif-lengths", default="3")
    parser.add_argument("--min-repeats", type=int, default=4)
    parser.add_argument("--flank", type=int, default=100)
    parser.add_argument("--step-x", type=int, default=8)
    parser.add_argument("--row-height", type=int, default=16)
    args = parser.parse_args()

    reference_files = [p for p in args.reference if p.is_file()]
    files = sorted(set(iter_fasta_files(args.inputs, args.recursive) + reference_files))
    if not files:
        raise SystemExit("No FASTA files found.")
    args.out_dir.mkdir(parents=True, exist_ok=True)
    motif_lengths = [int(x) for x in args.motif_lengths.split(",") if x.strip()]
    reference_set = {p.resolve() for p in reference_files}
    windows, support = build_repeat_windows(files, args.k, motif_lengths, args.min_repeats, args.flank, reference_set)
    out_html = args.out_dir / f"{args.prefix}.html"
    out_tsv = args.out_dir / f"{args.prefix}.windows.tsv"
    motif_tsv = args.out_dir / f"{args.prefix}.motif_summary.tsv"
    path_tsv = args.out_dir / f"{args.prefix}.path_summary.tsv"
    snarl_tsv = args.out_dir / f"{args.prefix}.snarl_like.tsv"
    chain_tsv = args.out_dir / f"{args.prefix}.chain_like.tsv"
    write_html(windows, support, out_html, f"{args.prefix}: repeat windows +/- {args.flank} bp", args.k, args.step_x, args.row_height)
    write_table(windows, out_tsv)
    write_summary_tables(windows, motif_tsv, path_tsv)
    write_snarl_like_tables(windows, snarl_tsv, chain_tsv)
    summary = args.out_dir / f"{args.prefix}.summary.txt"
    with summary.open("w", encoding="utf-8") as w:
        w.write(f"input_files\t{len(files)}\n")
        w.write(f"reference_files\t{len(reference_files)}\n")
        w.write(f"k\t{args.k}\n")
        w.write(f"windows\t{len(windows)}\n")
        w.write(f"flank\t{args.flank}\n")
        w.write(f"motif_lengths\t{','.join(map(str, motif_lengths))}\n")
        w.write(f"min_repeats\t{args.min_repeats}\n")
    print(out_html)
    print(out_tsv)
    print(motif_tsv)
    print(path_tsv)
    print(snarl_tsv)
    print(chain_tsv)
    print(summary)


if __name__ == "__main__":
    main()
