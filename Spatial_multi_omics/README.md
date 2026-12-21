# SpatialGlue and MultiGATE with TopoLa

## Overview

For Figure 6 and Supplementary Tables 6–8, we applied TopoLa to the joint embeddings from SpatialGlue and MultiGATE. We compared the original and enhanced embeddings using mclust with the reference domain count and Louvain without it.

## Installation

Follow the [spatial installation instructions](../REPRODUCE.md#installation-for-the-spatial-experiments) to install the Python dependencies and mclust.

## Datasets

The [eight input files](inputs/) contain one joint embedding for each combination of method and dataset. The four datasets cover the human hippocampus, Slide-tags melanoma, spatial RNA and metabolomics, and human lymph node section A1. Each file stores an embedding `X` and integer reference labels `y` in the same row order. [`settings.csv`](settings.csv) lists the dataset identifiers, domain counts, scales, embedding keys, label columns, devices and training epochs.

## How to use `demo.py`

Run the SpatialGlue example for human lymph node section A1 from this directory.

```sh
python3 demo.py --method SpatialGlue --dataset spatialglue_human_lymph_node_A1
```

To run both methods on all four datasets and compare the scores with the [reference results](../results/spatial_multiomics.csv), run the following commands.

```sh
python3 demo.py
python3 ../results/verify.py --e4 runs/selected.csv
```

The script writes `runs/selected.csv`. Add `--save-labels` to save cluster assignments.

## Parameters

The script standardizes each embedding and builds a graph $A$ with 15 cosine neighbors and exponential weights. With $B=AA^{\mathsf{T}}$ and scale $s$, it solves $(B+I/s)Y=BX$. The clustering routines read embeddings with eight significant digits.

Both clustering methods use seed 0. The mclust implementation uses the EEE model. Louvain uses a weighted 10-nearest-neighbor graph at resolution 0.2.

The script reads one fixed scale for each dataset, upstream model and clustering method. In the original experiment, we compared 13 powers of ten from $10^{-8}$ to $10^4$ using reference ARI on the same annotations. We broke ties using NMI, then AMI and, for Louvain, modularity.

## Retrain the upstream models

Use a separate environment for the [training dependencies](requirements-training.txt), including PyTorch, Scanpy and AnnData.

```sh
python3 -m pip install -r requirements-training.txt
```

Place `external/` in this directory or set `TOPOLA_E4_ROOT` to the directory containing `external/`.

1. Check out [MultiGATE](https://github.com/cuhklinlab/MultiGATE/tree/7e846af5c5f5cf6a8f318dd432b68fc0752030d3) and [SpatialGlue](https://github.com/JinmiaoChenLab/SpatialGlue/tree/7c976d811d27ace51ce47ae0ad94a068a7d222fa) in `external/repos/MultiGATE/` and `external/repos/SpatialGlue/`. Install the dependencies of SpatialGlue.
2. See `TORCH_RUN_SPECS` in [`multigate.py`](multigate.py) for the paired H5AD files. Place them under `external/repos/MultiGATE/Reproduce/clustering/`.
3. For the lymph node dataset, place `GSM8195494_A1_LN.h5ad` and `GSM8195498_A1_LN_Protein.h5ad` from [GSE263617](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE263617) in `external/data/E4_spatial_rna_protein/GEO_GSE263617/`. Place `adata_all_human_lymph_node_A1.h5ad` from the [SpatialGlue archive](https://zenodo.org/records/10362607) in `external/data/E4_spatial_rna_protein/reference_benchmark/`.

To train SpatialGlue on the hippocampus dataset and cluster the new embedding, run the following commands from this directory.

```sh
python3 train.py SpatialGlue multigate_human_hippocampus --device cpu
python3 demo.py --inputs trained --method SpatialGlue --dataset multigate_human_hippocampus
```

For MultiGATE, replace `SpatialGlue` with `MultiGATE` in both commands. Training used seed 2026 and the devices listed in [`settings.csv`](settings.csv). CPU and MPS can produce different partitions. Use `--force` to retrain an existing model.
