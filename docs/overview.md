# RNAcola

RNAcola is an analysis framework for studying subcellular RNA colocalization. It enables biologists to discover RNA distribution patterns inside cells from spatial transcriptomics data.

**Documentation and tutorials:** <https://rnacola.readthedocs.io/>

Related work in this direction has been published in [TODO] [1].

## 1. Overview

RNAcola analyzes RNA colocation communities in spatial transcriptomics data. The workflow has two stages:

**Stage 1: Detection of colocalized gene pairs**

Stage 1 is performed by the standalone program `cal_clscore` (a Python script and a C implementation with identical parameters). Given transcript coordinates and cell assignments at single-molecule resolution, it builds a null distribution for each gene pair by randomly permuting transcript locations while keeping the number of transcripts per gene fixed. It then tests whether the transcripts of two genes are significantly closer in space than expected by chance — that is, whether they are colocalized.

For every gene pair the output reports `p_value`, `min_p_value`, `effect_area`, `last_intersection`, `max_enrichment`, `max_z_score`, `max_enrichment_radius`, and `max_z_radius`, quantifying both the significance and the effect size of colocalization.

This stage is the foundation of the workflow: the significant gene pairs it produces become the edges of the network built in Stage 2.

**Stage 2: Network construction, community detection, and enrichment analysis**

Stage 2 is performed in Python with the `RNAcola` class, which inherits from `SpatialData`. It is demonstrated end to end in the tutorials:

| Step | What it does | Tutorial section |
|---|---|---|
| 1. Build the colocation network | Filter gene pairs by `p_value` (or a user-specified threshold) and build an undirected network with genes as nodes and significant colocation relationships as edges. | [Building communities](https://rnacola.readthedocs.io/en/latest/tutorials/merfish.html#building-communities) |
| 2. Community detection | Partition the network with the Leiden algorithm. Genes in the same community tend to colocalize spatially and may share biological processes or subcellular localization. | [Building communities](https://rnacola.readthedocs.io/en/latest/tutorials/merfish.html#building-communities) |
| 3. Subcellular localization enrichment | Using an organelle marker gene table, apply Fisher's exact test to each community and each localization region (nucleus, cytoplasm, membrane, …) to test whether a community is enriched in a given subcellular region. | [Community subcellular localization annotation](https://rnacola.readthedocs.io/en/latest/tutorials/merfish.html#community-subcellular-localization-annotation) |
| 4. Functional enrichment | Submit each community's gene list to DAVID for GO and other functional enrichment analyses, testing for enriched biological processes, molecular functions, or pathways. | [Community functional analysis](https://rnacola.readthedocs.io/en/latest/tutorials/merfish.html#community-functional-analysis) |
| 5. Visual inspection | Render the transcripts of a community's genes over the morphology image to confirm the spatial pattern directly. | [View community gene distribution](https://rnacola.readthedocs.io/en/latest/tutorials/merfish.html#view-community-gene-distribution) |
| 6. Per-cell and per-boundary scores | Compute the per-cell colocalization score (`lscore`) and test whether a gene's transcripts are enriched near a given boundary, such as the nuclear membrane. | [Computing lscore](https://rnacola.readthedocs.io/en/latest/tutorials/merfish.html#computing-lscore) |

Step-by-step tutorials, with code and figures, are available for three platforms:

- [MERFISH tutorial](https://rnacola.readthedocs.io/en/latest/tutorials/merfish.html)
- [NanoString tutorial](https://rnacola.readthedocs.io/en/latest/tutorials/nanostring.html)
- [Xenium tutorial](https://rnacola.readthedocs.io/en/latest/tutorials/xenium.html)

## 2. Before you start

### 2.1 Python dependencies

The example code uses or depends on the following Python packages:

- `spatialdata`
- `spatialdata-plot`
- `anndata`
- `numpy`
- `pandas`
- `scipy`
- `matplotlib`
- `networkx`
- `igraph`
- `leidenalg`
- `statsmodels`
- `shapely`
- `scikit-image`
- `tqdm`

### 2.2 Installation

Run the following command in the project root directory:

```bash
pip install .
```

### 2.3 Choosing the clscore implementation

Stage 1 is available in two implementations with **identical parameters and identical output**:

| Implementation | Location | Notes |
|---|---|---|
| **C (recommended)** | `release/` | Substantially faster; precompiled binaries provided. |
| Python | `script/cal_clscore.py` | Same interface; useful if you need to modify the algorithm. |

Precompiled C binaries:

| File | Platform |
|---|---|
| `clscore-x86_64-unknown-linux-musl` | Linux x86-64 |
| `clscore.exe` | Windows x86-64 |

The examples below use the C program. To use the Python version instead, replace the binary name with `python rnacola/cal_clscore.py`; all parameters are the same.

If no precompiled binary fits your platform, build from `release/clscore.c`, which has no third-party dependencies:

```bash
# Linux
gcc -O3 -std=c11 -ffp-contract=off -pthread clscore.c -o clscore -lm

# Windows (MinGW)
gcc -O3 -std=c11 -ffp-contract=off clscore.c -o clscore.exe -lm
```

> **Note:** keep `-ffp-contract=off` and do **not** enable `-ffast-math`, otherwise the last digits of floating-point results may differ from the reference output.

### 2.4 Example data

The full dataset used in this tutorial can be downloaded from: [TODO]

Data description: [TODO]

## 3. Usage

### 3.1 Stage 1: Detection of colocalized gene pairs

The input is a CSV file with at least six columns: gene name, x, y, z, an unused column, and cell type.

**1. All gene pairs (default)**

```bash
clscore-x86_64-unknown-linux-musl \
  -i transcripts_with_celltype.all_samples.csv \
  -o ./pair.result.tsv
```

**2. A specific list of gene pairs**

`--pair-file` takes a two-column CSV (`observe_gene,reference_gene`). Only these pairs are computed, which is much faster when you already know which pairs you care about. Every listed pair is written to the output, even when its observed count is zero.

```bash
clscore-x86_64-unknown-linux-musl \
  -i transcripts_with_celltype.all_samples.csv \
  -o ./pair.result.tsv \
  --pair-file pair-file.csv
```

By default the reverse pair is added automatically, so a single `A,B` line produces both `A→B` and `B→A` rows. The two directions are numerically identical, so add `--no-reverse` if you only want the direction written in the file:

```bash
clscore-x86_64-unknown-linux-musl \
  -i transcripts_with_celltype.all_samples.csv \
  -o ./pair.result.tsv \
  --pair-file pair-file.csv --no-reverse
```

**3. A specific cell subpopulation**

```bash
clscore-x86_64-unknown-linux-musl \
  -i transcripts_with_celltype.all_samples.csv \
  -o ./pair.result.tsv \
  --select-cell Mel-1
```

`--select-cell` accepts several values, for example `--select-cell Gra Basal-1 Basal-2`.

**4. Interrupting and resuming**

Both implementations write a checkpoint after every permutation. If a run is interrupted, rerun the same command and it resumes where it stopped; you can also raise `--n-permutations` to extend a finished run. The checkpoint is stored next to the output file unless `--checkpoint-dir` says otherwise. A checkpoint is discarded automatically when the input data or the analysis parameters change.


### 3.2 Stage 2: Network construction, community detection, and enrichment analysis

Stage 2 reads the TSV produced by Stage 1 and is run in Python:

```python
import spatialdata_plot  # noqa: F401 - registers the SpatialData plotting extension
import spatialdata as sd
from rnacola import RNAcola

# 1. Read SpatialData and convert it into an RNAcola object
sdata = sd.read_zarr("path/to/sample.zarr")
rdata = RNAcola(
    images=sdata.images,
    labels=sdata.labels,
    points=sdata.points,
    shapes=sdata.shapes,
    tables=sdata.tables,
)

# 2. Read the colocalization results from Stage 1
rdata.read_clscore(input_file="path/to/pair.result.tsv")

# 3. Build the colocation network and detect communities with Leiden
communities = rdata.build_gene_colocation_communities(
    pval_threshold=0.01,
    resolution=1,
    random_seed=42,
)

# 4. Subcellular-region enrichment
rdata.community_enrich_region(gene_loc_file="path/to/gene_loc.csv")
rdata.draw_community_enrich("./community_heatmap.png")

# 5. GO functional enrichment (requires an email address and network access)
go_df = rdata.run_david_go(ensg_list, "you@example.com")
```

The complete analysis, including visualization and the per-cell `lscore`, is demonstrated in the tutorials:

- [MERFISH tutorial](https://rnacola.readthedocs.io/en/latest/tutorials/merfish.html)
- [NanoString tutorial](https://rnacola.readthedocs.io/en/latest/tutorials/nanostring.html)
- [Xenium tutorial](https://rnacola.readthedocs.io/en/latest/tutorials/xenium.html)

## Additional resources

- [API reference](https://rnacola.readthedocs.io/en/latest/api.html) — all public methods and their parameters
- [Quick start](https://rnacola.readthedocs.io/en/latest/quickstart.html)
- [Command-line reference](https://rnacola.readthedocs.io/en/latest/cli.html)

## Acknowledgments

For more information, please visit LCB: [TODO: main website]

## References

[1] [TODO]
