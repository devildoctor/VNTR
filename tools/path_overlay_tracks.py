#!/usr/bin/env python3
from __future__ import annotations

import argparse
import html
import json
from pathlib import Path

from path_overlay_graph import iter_fasta_files, read_fasta_records, sample_name, kmers_for_path


PALETTE = [
    "#2563eb",
    "#d9480f",
    "#7c3aed",
    "#059669",
    "#ca8a04",
    "#db2777",
    "#0891b2",
    "#4f46e5",
    "#65a30d",
    "#dc2626",
]
DNA = set("ACGT")


def color_for_kmer(kmer: str):
    value = 0
    for ch in kmer:
        value = (value * 131 + ord(ch)) & 0xFFFFFFFF
    return PALETTE[value % len(PALETTE)]


def find_tandem_repeats(seq: str, motif_lengths: list[int], min_repeats: int):
    repeats = []
    n = len(seq)
    for motif_len in motif_lengths:
        i = 0
        while i <= n - motif_len * min_repeats:
            motif = seq[i : i + motif_len]
            if set(motif) - DNA:
                i += 1
                continue
            j = i + motif_len
            while j <= n - motif_len and seq[j : j + motif_len] == motif:
                j += motif_len
            copies = (j - i) // motif_len
            if copies >= min_repeats:
                repeats.append(
                    {
                        "start": i,
                        "end": j,
                        "motif": motif,
                        "motifLength": motif_len,
                        "copies": copies,
                        "sequence": seq[i:j],
                    }
                )
                i = j
            else:
                i += 1
    repeats.sort(key=lambda r: (r["start"], -r["end"], r["motif"]))
    out = []
    seen = set()
    for repeat in repeats:
        key = (repeat["start"], repeat["end"], repeat["motif"])
        if key not in seen:
            seen.add(key)
            out.append(repeat)
    return out


def build_tracks(files: list[Path], k: int, max_paths: int | None, motif_lengths: list[int], min_repeats: int):
    tracks = []
    node_support = {}
    for fasta in files:
        records = list(read_fasta_records(fasta))
        multi = len(records) > 1
        for header, seq in records:
            pname = sample_name(fasta, header, multi)
            kpath = kmers_for_path(seq, k)
            if len(kpath) < 2:
                continue
            for km in set(kpath):
                node_support[km] = node_support.get(km, 0) + 1
            tracks.append(
                {
                    "name": pname,
                    "header": header,
                    "file": str(fasta),
                    "length": len(seq),
                    "kmers": kpath,
                    "repeats": find_tandem_repeats(seq, motif_lengths, min_repeats),
                }
            )
            if max_paths and len(tracks) >= max_paths:
                return tracks, node_support
    return tracks, node_support


def write_repeat_table(tracks, out_path: Path):
    with out_path.open("w", encoding="utf-8") as w:
        w.write("path_name\tmotif\tmotif_length\tstart_0based\tend_0based\trepeat_count\tlength\tsequence\n")
        for track in tracks:
            for repeat in track["repeats"]:
                w.write(
                    f"{track['name']}\t{repeat['motif']}\t{repeat['motifLength']}\t"
                    f"{repeat['start']}\t{repeat['end']}\t{repeat['copies']}\t"
                    f"{repeat['end'] - repeat['start']}\t{repeat['sequence']}\n"
                )


def write_html(tracks, node_support, k: int, out_path: Path, title: str, step_x: int, row_h: int):
    max_steps = max(len(t["kmers"]) for t in tracks)
    width = max(1200, 180 + max_steps * step_x)
    height = max(700, 80 + len(tracks) * row_h)

    kmers = sorted(node_support)
    kid = {km: i for i, km in enumerate(kmers)}
    kmer_table = [
        {"id": kid[km], "seq": km, "support": node_support[km], "color": color_for_kmer(km)}
        for km in kmers
    ]
    track_json = []
    for t in tracks:
        track_json.append(
            {
                "name": t["name"],
                "header": t["header"],
                "file": t["file"],
                "length": t["length"],
                "kmers": [kid[km] for km in t["kmers"]],
                "repeats": t["repeats"],
            }
        )
    payload = {
        "k": k,
        "kmers": kmer_table,
        "tracks": track_json,
        "stepX": step_x,
        "rowH": row_h,
        "width": width,
        "height": height,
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
    #viewport {{ height: calc(100vh - 86px); overflow: hidden; cursor: grab; background: #f3f4f6; }}
    #viewport.dragging {{ cursor: grabbing; }}
    svg {{ background: #fbfbf8; transform-origin: 0 0; }}
    .track-line {{ stroke: #cbd5e1; stroke-width: 2; fill: none; }}
    .track-line.active {{ stroke: #dc2626; stroke-width: 4; }}
    .kmer-dot {{ stroke: white; stroke-width: .8; cursor: pointer; }}
    .kmer-dot.faded {{ opacity: .18; }}
    .kmer-dot.active {{ stroke: #111827; stroke-width: 2.5; }}
    .repeat-box {{ fill: #fde047; opacity: .34; stroke: #ca8a04; stroke-width: .7; cursor: pointer; }}
    .repeat-box.faded {{ opacity: .10; }}
    .repeat-box.active {{ fill: #fb7185; opacity: .60; stroke: #be123c; stroke-width: 1.8; }}
    .track-label {{ font-size: 11px; fill: #374151; dominant-baseline: middle; }}
    .badge {{ display: inline-block; padding: 2px 8px; margin-right: 6px; border-radius: 12px; background: #eef2ff; }}
    #details {{ position: fixed; right: 14px; bottom: 14px; width: 380px; max-height: 42vh; overflow: auto; background: white; border: 1px solid #d1d5db; box-shadow: 0 12px 30px rgba(15,23,42,.16); padding: 10px; font-size: 12px; }}
    code {{ font-family: Consolas, monospace; word-break: break-all; }}
  </style>
</head>
<body>
<header>
  <h1>{title_escaped}</h1>
  <div class="controls">
    <span id="stats"></span>
    <label>Path <select id="trackSelect"></select></label>
    <label>Search <input id="search" placeholder="sample, k-mer, or motif"></label>
    <button id="zoomIn">Zoom in</button>
    <button id="zoomOut">Zoom out</button>
    <button id="reset">Reset</button>
    <label><input type="checkbox" id="toggleRepeats" checked> Tandem repeats</label>
  </div>
</header>
<div id="viewport">
  <svg id="svg" width="{width}" height="{height}" viewBox="0 0 {width} {height}">
    <g id="content"></g>
  </svg>
</div>
<div id="details">Drag to pan; mouse wheel to zoom. Yellow boxes mark tandem repeats detected from the original sequence.</div>
<script>
const DATA = {data};
const kmerById = new Map(DATA.kmers.map(k => [k.id, k]));
const viewport = document.getElementById('viewport');
const svg = document.getElementById('svg');
const content = document.getElementById('content');
const details = document.getElementById('details');
let scale = 1, tx = 0, ty = 0;

document.getElementById('stats').innerHTML =
  `<span class="badge">k: ${{DATA.k}}</span><span class="badge">paths: ${{DATA.tracks.length}}</span><span class="badge">unique k-mers: ${{DATA.kmers.length}}</span><span class="badge">repeats: ${{DATA.tracks.reduce((a,t)=>a+t.repeats.length,0)}}</span><span class="badge">canvas: ${{DATA.width}} x ${{DATA.height}}</span>`;

function applyTransform() {{
  svg.style.transform = `translate(${{tx}}px, ${{ty}}px) scale(${{scale}})`;
}}

function make(tag, attrs = {{}}, text = '') {{
  const el = document.createElementNS('http://www.w3.org/2000/svg', tag);
  for (const [k, v] of Object.entries(attrs)) el.setAttribute(k, v);
  if (text) el.textContent = text;
  return el;
}}

function polylinePoints(track, y) {{
  const pts = [];
  for (let i = 0; i < track.kmers.length; i++) pts.push(`${{150 + i * DATA.stepX}},${{y}}`);
  return pts.join(' ');
}}

function draw() {{
  for (let i = 0; i < DATA.tracks.length; i++) {{
    const t = DATA.tracks[i];
    const y = 50 + i * DATA.rowH;
    for (const r of t.repeats) {{
      const box = make('rect', {{
        x: 150 + r.start * DATA.stepX,
        y: y - DATA.rowH * 0.42,
        width: Math.max(4, (r.end - r.start) * DATA.stepX),
        height: DATA.rowH * 0.84,
        class: 'repeat-box',
        'data-track': t.name,
        'data-motif': r.motif
      }});
      box.appendChild(make('title', {{}}, `${{t.name}}\\nmotif: ${{r.motif}}\\nstart: ${{r.start}}\\nend: ${{r.end}}\\ncopies: ${{r.copies}}`));
      box.addEventListener('click', () => showRepeat(t, r));
      content.appendChild(box);
    }}
    content.appendChild(make('text', {{x: 10, y, class: 'track-label'}}, t.name));
    const line = make('polyline', {{points: polylinePoints(t, y), class: 'track-line', 'data-track': t.name}});
    line.appendChild(make('title', {{}}, `${{t.name}}\\nlength: ${{t.length}}\\nk-mers: ${{t.kmers.length}}`));
    content.appendChild(line);
    for (let j = 0; j < t.kmers.length; j++) {{
      const km = kmerById.get(t.kmers[j]);
      const dot = make('circle', {{
        cx: 150 + j * DATA.stepX,
        cy: y,
        r: Math.max(2.2, Math.min(6, 2.5 + km.support / DATA.tracks.length * 5)),
        fill: km.color,
        class: 'kmer-dot',
        'data-track': t.name,
        'data-kmer': km.seq,
        'data-step': j
      }});
      dot.appendChild(make('title', {{}}, `${{t.name}}\\nstep: ${{j}}\\nk-mer: ${{km.seq}}\\nsupport paths: ${{km.support}}`));
      dot.addEventListener('click', () => showKmer(t, km, j));
      content.appendChild(dot);
    }}
  }}
}}

function fillSelect() {{
  const sel = document.getElementById('trackSelect');
  sel.innerHTML = '<option value="">All paths</option>';
  for (const t of DATA.tracks) {{
    const opt = document.createElement('option');
    opt.value = t.name;
    opt.textContent = t.name;
    sel.appendChild(opt);
  }}
}}

function clearHighlight() {{
  document.querySelectorAll('.active').forEach(e => e.classList.remove('active'));
  document.querySelectorAll('.faded').forEach(e => e.classList.remove('faded'));
}}

function highlightTrack(name) {{
  clearHighlight();
  if (!name) {{
    details.textContent = 'Showing all paths.';
    return;
  }}
  document.querySelectorAll('.kmer-dot,.repeat-box').forEach(e => {{
    if (e.dataset.track !== name) e.classList.add('faded');
    else e.classList.add('active');
  }});
  document.querySelectorAll('.track-line').forEach(e => {{
    if (e.dataset.track === name) e.classList.add('active');
  }});
  const t = DATA.tracks.find(x => x.name === name);
  details.innerHTML = `<b>${{t.name}}</b><br>length: ${{t.length}}<br>k-mers: ${{t.kmers.length}}<br>tandem repeats: ${{t.repeats.length}}<br><code>${{t.file}}</code><br><code>${{t.header}}</code>`;
}}

function showKmer(track, km, step) {{
  document.getElementById('trackSelect').value = track.name;
  highlightTrack(track.name);
  document.querySelectorAll(`[data-kmer="${{km.seq}}"]`).forEach(e => e.classList.add('active'));
  details.innerHTML = `<b>${{track.name}}</b><br>step: ${{step}}<br>k-mer: <code>${{km.seq}}</code><br>support paths: ${{km.support}}`;
}}

function showRepeat(track, r) {{
  document.getElementById('trackSelect').value = track.name;
  highlightTrack(track.name);
  document.querySelectorAll('.repeat-box.active').forEach(e => e.classList.remove('active'));
  document.querySelectorAll(`.repeat-box[data-track="${{track.name}}"][data-motif="${{r.motif}}"]`).forEach(e => e.classList.add('active'));
  details.innerHTML = `<b>${{track.name}}</b><br><b>Tandem repeat</b><br>motif: <code>${{r.motif}}</code><br>start: ${{r.start}}<br>end: ${{r.end}}<br>copies: ${{r.copies}}<br>length: ${{r.end-r.start}}<br><code>${{r.sequence}}</code>`;
}}

function search(q) {{
  clearHighlight();
  if (!q) return;
  const query = q.toUpperCase();
  const track = DATA.tracks.find(t => t.name.toUpperCase().includes(query));
  if (track) {{
    document.getElementById('trackSelect').value = track.name;
    highlightTrack(track.name);
    return;
  }}
  const dots = document.querySelectorAll(`[data-kmer="${{query}}"]`);
  dots.forEach(e => e.classList.add('active'));
  const boxes = document.querySelectorAll(`.repeat-box[data-motif="${{query}}"]`);
  boxes.forEach(e => e.classList.add('active'));
  details.innerHTML = `<b>Search</b><br><code>${{query}}</code><br>k-mer occurrences: ${{dots.length}}<br>repeat intervals: ${{boxes.length}}`;
}}

let dragging = false, sx = 0, sy = 0, ox = 0, oy = 0;
viewport.addEventListener('mousedown', e => {{
  dragging = true; sx = e.clientX; sy = e.clientY; ox = tx; oy = ty;
  viewport.classList.add('dragging');
}});
window.addEventListener('mouseup', () => {{ dragging = false; viewport.classList.remove('dragging'); }});
window.addEventListener('mousemove', e => {{
  if (!dragging) return;
  tx = ox + e.clientX - sx; ty = oy + e.clientY - sy; applyTransform();
}});
viewport.addEventListener('wheel', e => {{
  e.preventDefault();
  scale = Math.max(.08, Math.min(5, scale * (e.deltaY < 0 ? 1.12 : 0.89)));
  applyTransform();
}}, {{passive: false}});

document.getElementById('zoomIn').onclick = () => {{ scale *= 1.2; applyTransform(); }};
document.getElementById('zoomOut').onclick = () => {{ scale *= .8; applyTransform(); }};
document.getElementById('reset').onclick = () => {{ scale = 1; tx = 0; ty = 0; applyTransform(); clearHighlight(); }};
document.getElementById('trackSelect').onchange = e => highlightTrack(e.target.value);
document.getElementById('search').onchange = e => search(e.target.value);
document.getElementById('toggleRepeats').onchange = e => {{
  document.querySelectorAll('.repeat-box').forEach(box => box.style.display = e.target.checked ? '' : 'none');
}};

draw();
fillSelect();
applyTransform();
</script>
</body>
</html>"""

    out_path.write_text(html_text, encoding="utf-8")


def main():
    parser = argparse.ArgumentParser(description="Draw every FASTA record as a draggable path track.")
    parser.add_argument("inputs", nargs="+", type=Path)
    parser.add_argument("-k", type=int, default=3)
    parser.add_argument("-o", "--out-dir", type=Path, default=Path("path_tracks_out"))
    parser.add_argument("--prefix", default="path_tracks")
    parser.add_argument("--recursive", action="store_true")
    parser.add_argument("--max-paths", type=int, default=None)
    parser.add_argument("--step-x", type=int, default=10)
    parser.add_argument("--row-height", type=int, default=18)
    parser.add_argument("--motif-lengths", default="3", help="comma-separated motif lengths to scan")
    parser.add_argument("--min-repeats", type=int, default=4)
    args = parser.parse_args()

    files = iter_fasta_files(args.inputs, args.recursive)
    if not files:
        raise SystemExit("No FASTA files found.")
    args.out_dir.mkdir(parents=True, exist_ok=True)
    motif_lengths = [int(x) for x in args.motif_lengths.split(",") if x.strip()]
    tracks, node_support = build_tracks(files, args.k, args.max_paths, motif_lengths, args.min_repeats)
    out = args.out_dir / f"{args.prefix}.html"
    write_html(tracks, node_support, args.k, out, f"{args.prefix}: path tracks, k={args.k}", args.step_x, args.row_height)
    repeats = args.out_dir / f"{args.prefix}.tandem_repeats.tsv"
    write_repeat_table(tracks, repeats)
    summary = args.out_dir / f"{args.prefix}.summary.txt"
    with summary.open("w", encoding="utf-8") as w:
        w.write(f"input_files\t{len(files)}\n")
        w.write(f"paths\t{len(tracks)}\n")
        w.write(f"k\t{args.k}\n")
        w.write(f"unique_kmers\t{len(node_support)}\n")
        w.write(f"tandem_repeats\t{sum(len(t['repeats']) for t in tracks)}\n")
        w.write(f"motif_lengths\t{','.join(map(str, motif_lengths))}\n")
        w.write(f"min_repeats\t{args.min_repeats}\n")
        w.write(f"step_x\t{args.step_x}\n")
        w.write(f"row_height\t{args.row_height}\n")
    print(out)
    print(repeats)
    print(summary)


if __name__ == "__main__":
    main()
