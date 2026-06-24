# dank

Tools and outputs for repeat-aware graph analysis around IRF2BPL and related
motif/path visualizations.

## Contents

- `tools/`: scripts for graph construction, path inspection, repeat-aware graph
  simplification, and HTML visualization.
- `数据/outputs/pggb_preserving_repeat_graph/`: pangenome/repeat graph outputs,
  including the simplified repeat-block GFA and visualization.
- `IRF2BPL_*`: earlier IRF2BPL path graph, repeat-window, and visualization
  experiments.

## Simplified Repeat Graph

The simplified graph keeps non-repeat PGGB structure intact and collapses each
continuous repeat motif run in a path into a repeat-block allele. Path records
retain repeat unit counts and motif composition through `RC`, `RB`, and `MC`
tags.

Generate the simplified GFA and count tables:

```powershell
python tools/simplify_repeat_graph.py 数据/outputs/pggb_preserving_repeat_graph/hybrid_repeat_aware_graph.gfa
```

Generate the self-contained HTML visualization:

```powershell
python tools/visualize_simplified_repeat_graph.py `
  --gfa 数据/outputs/pggb_preserving_repeat_graph/simplified_repeat_graph.gfa `
  --alleles 数据/outputs/pggb_preserving_repeat_graph/simplified_repeat_block_alleles.tsv `
  --path-counts 数据/outputs/pggb_preserving_repeat_graph/simplified_repeat_path_counts.tsv `
  --output 数据/outputs/pggb_preserving_repeat_graph/simplified_repeat_graph_visualization.html
```

Main generated files:

- `simplified_repeat_graph.gfa`
- `simplified_repeat_path_counts.tsv`
- `simplified_repeat_block_alleles.tsv`
- `simplified_repeat_graph_visualization.html`
