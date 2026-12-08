# Quick start

## Installation

```bash
pip install -e .
```

## Dependencies

The main dependencies are `spatialdata`, `spatialdata-plot`, `anndata`, `numpy`,
`pandas`, `scipy`, `matplotlib`, `networkx`, `igraph`, `leidenalg`,
`statsmodels`, `shapely`, `scikit-image`, `minisom`, and `tqdm`. See
`setup.py` for the complete list.

## Typical workflow

### Step 1: Compute colocalization scores (command line)

This is done by the `cal_clscore` program; see {doc}`cli` for all parameters and
for the precompiled C binaries:

```bash
clscore-x86_64-unknown-linux-musl \
  -i transcripts.csv \
  -o gene_colocation.tsv
```

The Python implementation accepts the same parameters:

```bash
python script/cal_clscore.py -i transcripts.csv -o gene_colocation.tsv
```

### Step 2: Network, communities, and enrichment (Python)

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

# 2. Read the colocalization results from the previous step
rdata.read_clscore(input_file="path/to/gene_colocation.tsv")

# 3. Build the colocation network and detect communities with Leiden
communities = rdata.build_gene_colocation_communities(
    pval_threshold=0.01,
    resolution=1.5,
    random_seed=42,
)

# 4. GO functional enrichment (requires an email address and network access)
go = rdata.run_david_go(gene_list=communities[0], email="you@example.com")

# 5. Subcellular-region enrichment
rdata.community_enrich_region(gene_loc_file="path/to/gene_loc.csv")

# 6. Export communities for import into Cytoscape
rdata.save_communities(output_dir="path/to/output/")
```

## Tutorials

The following tutorial pages are generated from the project's Jupyter Notebooks.
They preserve the original code and saved outputs:

- {doc}`NanoString tutorial <tutorials/nanostring>` — NanoString data
- {doc}`MERFISH tutorial <tutorials/merfish>` — subcellular localization and colocalization analysis on MERFISH data
- {doc}`Xenium tutorial <tutorials/xenium>` — Xenium data

```{tip}
See {doc}`api` for the full list of public methods and their parameters.
```
