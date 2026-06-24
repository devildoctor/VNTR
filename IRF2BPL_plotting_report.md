# IRF2BPL 区域测序数据制图工具效果汇报

## 1. 数据与目标

本次分析对象为 IRF2BPL 区域的局部序列数据，主要包括参考序列与 HPRC 单倍型序列。当前重点关注该区域内短串联重复及其样本间差异，尤其是 CAG、GCG、GCC、CAA 等 motif 的组成变化。

本次比较的绘图/构图工具包括：

- PGGB：用于从多条同源 FASTA 序列构建局部泛基因组图。
- vg：用于读取/转换 PGGB 图，也可基于 MAFFT 多序列比对从头构建 variation graph。
- TRviz：用于把重复区域按 motif 分解，并以 motif-level 热图展示重复组成。

## 2. 主要结果概览

| 工具/流程 | 输入 | 输出 | 图结构/结果 | 适合回答的问题 |
|---|---|---|---|---|
| PGGB | Refs + HPRC FASTA | GFA、OG、PNG | 87 nodes、127 edges、47 paths | IRF2BPL 区域整体泛基因组结构如何，重复区在哪里分叉 |
| vg 读取 PGGB 图 | PGGB GFA | VG、JSON | 继承 PGGB 的 87 nodes、127 edges、47 paths | 节点、边、路径如何用 vg 的 node/edge/path 表达 |
| vg 从 MSA 构图 | MAFFT alignment | VG、GFA、JSON | 155 nodes、197 edges、47 paths | vg 从头构图时如何切节点、建边 |
| TRviz 1-500 bp | HPRC 前 500 bp FASTA | motif plot | 图较杂，motif map 过多 | 粗略定位重复区，不适合作主图 |
| TRviz 250-360 bp | HPRC 250-360 bp FASTA | motif plot | CAG/GCG/GCC/CAA 信号清楚 | 最适合展示 CAG-rich repeat 与 interruptions |
| TRviz 360-460 bp | HPRC 360-460 bp FASTA | motif plot | repeat + flanking 混合，杂项 motif 多 | 可作为辅助，不建议作为主图 |

## 3. PGGB 制图效果

PGGB 使用多条 IRF2BPL 区域 FASTA 序列构建局部泛基因组图。该图包含：

```text
nodes = 87
edges = 127
paths = 47
total node sequence = 2447 bp
max node length = 439 bp
min node length = 1 bp
```

PGGB 图中：

- node 表示一段 DNA 序列片段。
- edge 表示某些样本中两个 node 是相邻连接的。
- path 表示一条输入 FASTA 序列穿过图的路线。

PGGB 对本数据的效果较好。它把 IRF2BPL 区域中大部分保守序列保留为较长节点，同时在重复/变异密集区切成短节点和分支。主要复杂区域集中在节点 13-48 附近，其中包含 CAG、GCG、GCC 等短重复结构。

代表性长节点包括：

```text
node 72 = 439 bp
node 57 = 313 bp
node 69 = 233 bp
node 81 = 230 bp
node 42 = 108 bp，CAG-rich 区域
```

代表性重复节点包括：

```text
CAG / CA / GCG / GCC / GCCGCC 等短节点
```

PGGB 图像：

![PGGB graph layout](C:/Users/Think/Desktop/数据/IRF2BPL.HPRC.fa.3034e58.11fba48.904d69e.smooth.final.og.lay.draw_multiqc.png)

图像解读：

- 大部分路径近似平行，说明多数区域共线。
- 左侧弯折、分叉和路径压缩区域对应主要重复/变异区。
- 图结构不呈现大规模复杂重排，说明该 IRF2BPL 数据的主要差异是局部 repeat/indel/motif composition 差异。

## 4. vg 制图与转换效果

### 4.1 vg 读取 PGGB 图

使用 `vg convert` 将 PGGB 的 GFA 转换为 vg 图，再通过 `vg view -j` 导出 JSON。此时 vg 没有重新构图，而是继承 PGGB 的结构：

```text
GFA S 行 -> vg node
GFA L 行 -> vg edge
GFA P 行 -> vg path.mapping
```

对应结果：

```text
nodes = 87
edges = 127
paths = 47
```

在 JSON 中：

```json
"node": [{"id": "42", "sequence": "CAGCAG..."}]
"edge": [{"from": "42", "to": "46"}]
"path": [{"name": "seq10_14.0", "mapping": [...]}]
```

解释：

- `node.id` 是节点编号。
- `node.sequence` 是节点代表的 DNA 序列。
- `edge.from` 和 `edge.to` 表示节点连接。
- `path.mapping` 表示某个样本/单倍型依次经过哪些节点。
- `rank` 表示节点在 path 中的顺序。

此流程适合学习 PGGB 图在 vg 数据结构中的表达方式。

### 4.2 vg 从 MAFFT MSA 从头构图

另一条流程是：

```text
Refs + HPRC FASTA
  -> MAFFT 多序列比对
  -> vg construct -M
  -> VG/GFA/JSON
```

该图结果为：

```text
nodes = 155
edges = 197
paths = 47
total node sequence = 2455 bp
max node length = 32 bp
min node length = 1 bp
```

该图比 PGGB 图更碎，主要原因是构图时使用了 `-m 32`，限制最大节点长度为 32 bp。因此即使是保守区域，也会被切成多个 32 bp 以内的节点。

vg-MSA 图的特点：

- 节点数更多，边数更多。
- 每条 path 的 steps 更多。
- 适合学习 MSA 如何被转化为 variation graph。
- 不如 PGGB 图简洁，但有利于观察构图算法如何在每个比对分歧处切节点。

对比：

| 指标 | PGGB 图 | vg-MSA 图 |
|---|---:|---:|
| nodes | 87 | 155 |
| edges | 127 | 197 |
| paths | 47 | 47 |
| max node length | 439 bp | 32 bp |
| total node sequence | 2447 bp | 2455 bp |

结论：vg 从 MSA 从头构图可用，但对本数据而言图更碎；PGGB 图更适合作为主图，vg-MSA 图更适合作为方法学比较。

## 5. TRviz 制图效果

TRviz 不构建 node/edge/path 图，而是将重复序列拆解成 motif 串，再进行 motif-level alignment 和可视化。

其基本逻辑是：

```text
DNA sequence
  -> motif decomposition
  -> motif-level alignment
  -> colored motif matrix
```

图中：

- 每一行代表一条 HPRC 序列。
- 每个彩色块代表一个 motif。
- 白色空缺代表 alignment gap。
- 同色连续块表示同一 motif 连续重复。
- 不同颜色插入表示 repeat interruption。

### 5.1 1-500 bp 区间

1-500 bp 图像包含较多非重复侧翼序列，导致 motif map 过于复杂，图例拥挤。

![TRviz 1-500](C:/Users/Think/Desktop/数据/IRF2BPL_HPRC_1_500.png)

结论：该图适合粗略观察，但不适合作为主汇报图。

### 5.2 250-360 bp 区间

该区间是目前最适合展示的 TRviz 图。

motif 统计：

```text
CAG 640
GCG 356
GCC 225
CAA 176
GCA  88
```

![TRviz 250-360](C:/Users/Think/Desktop/数据/IRF2BPL_HPRC_250_360.png)

![TRviz 250-360 motif map](C:/Users/Think/Desktop/数据/IRF2BPL_HPRC_250_360_motif_map.png)

解读：

- CAG 是最主要 motif。
- GCG、GCC、CAA 是主要 interruption 或替代 motif。
- 样本间存在明显 motif 拷贝数和排列差异。
- 该区间可以作为 IRF2BPL 重复区域的核心展示图。

### 5.3 360-460 bp 区间

motif 统计：

```text
CAG 175
CAA 130
GCC 100
TGC  79
CGC  73
GCG  52
CTG  50
```

![TRviz 360-460](C:/Users/Think/Desktop/数据/IRF2BPL_HPRC_360_460.png)

![TRviz 360-460 motif map](C:/Users/Think/Desktop/数据/IRF2BPL_HPRC_360_460_motif_map.png)

解读：

- 该区间仍有 CAG/CAA/GCC 信号。
- 但出现较多杂项 motif，提示该区间可能包含 repeat 与 flanking sequence 的混合。
- 适合作为辅助图，不如 250-360 bp 区间清晰。

## 6. 三类工具的节点/边或结构含义比较

### PGGB

PGGB 是构图工具。

```text
输入：多条同源 FASTA
输出：GFA、OG、PNG
node：多序列比对后得到的 DNA 片段
edge：样本中相邻 DNA 片段的连接关系
path：每条输入序列穿过图的路径
```

PGGB 适合表达：

- 共享保守区。
- 局部 indel。
- repeat copy number 差异。
- motif 组成变化造成的分支。

### vg

vg 是通用 variation graph 工具箱。

如果输入 PGGB GFA：

```text
vg 继承 PGGB 的 node/edge/path
```

如果用 `vg construct -M` 从 MSA 构图：

```text
MSA 中连续一致区域 -> node
MSA 中差异/gap 位置 -> 分支
样本中相邻 block -> edge
每条序列 -> path
```

vg 适合：

- 图格式转换。
- JSON 化解析 node/edge/path。
- 构建索引。
- 后续 reads-to-graph mapping。
- 从图中导出变异。

### TRviz

TRviz 不是 node/edge 图工具。

```text
输入：重复区域 FASTA + motif 列表
输出：motif composition 图
基本单元：motif，而不是 graph node
```

TRviz 适合：

- 展示 CAG/GCG/GCC/CAA 的组成。
- 比较不同样本的 motif 拷贝数。
- 发现 interruption。
- 解释 PGGB/vg 中复杂 repeat 分支的生物学含义。

## 7. 本数据上的推荐结论

对 IRF2BPL 这批局部测序/单倍型序列，推荐主线如下：

```text
PGGB 作为主构图工具
vg 作为图结构解析和方法学比较工具
TRviz 作为重复 motif 解释和展示工具
```

具体结论：

1. PGGB 对该数据最适合作主图。它能清楚表达 IRF2BPL 区域的整体泛基因组结构，并定位左侧 CAG/GCG/GCC-rich 复杂区。
2. vg 读取 PGGB 图后，可以用 JSON 形式清楚展示 node、edge、path 的构成；vg 从 MSA 从头构图也可行，但图更碎。
3. TRviz 在 250-360 bp 区间表现最好，能够直观展示该区域主要由 CAG repeat 组成，同时存在 GCG、GCC、CAA 等 interruption。
4. 1-500 bp 和 360-460 bp 的 TRviz 图都包含较多非核心重复信息，不如 250-360 bp 图适合作汇报主图。

## 8. 建议后续分析

建议下一步做三件事：

1. 重新命名 FASTA header，将 `seq1_65.5` 这类名称替换为真实样本名、haplotype 和 repeat 数，方便把 path 与样本对应。
2. 以 `250-360 bp` 作为 repeat core 区间，继续优化 TRviz motif 列表。
3. 如果有 PacBio HiFi BAM/CRAM，可继续使用 TRGT 对 IRF2BPL 重复区域进行 reads-level repeat genotyping，并与 PGGB/TRviz 结果互相验证。

