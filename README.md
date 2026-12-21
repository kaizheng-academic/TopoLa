# TopoLa

TopoLa: A Universal Framework to Enhance Cell Representations for Single-cell and Spatial Omics through Topology-encoded Latent Network Geometry

<p align="center">
  <img src="src/TopoLa.png" width="400" alt="Overview of TopoLa" />
</p>

TopoLa uses shared neighbors and higher-order connections to refine a matrix with one row per cell or spatial spot. TopoLa distance (TLd) scores the relationships between rows. TopoConv uses these scores to combine rows while preserving the dimensions of the input.

## How to use `TopoLa.m`

Save your matrix as `A` in `input.mat` or download the [example input](https://drive.google.com/file/d/1Cl9BmLQS7zJ8SlkF1OxHuargU5fbUNFi/view?usp=share_link). Place the file in the repository root and run the following command there.

```sh
matlab -batch "TopoLa"
```

[`TopoLa.m`](TopoLa.m) saves the enhanced matrix as `Matrix` in `output.mat`. We tested the script on macOS Sonoma 14.1.2, Ubuntu 18.04.6 LTS and Windows 10.

To specify the penalty $\lambda$ directly, use [`topoconv.m`](topoconv.m) in MATLAB or [`topola.py`](topola.py) in Python. The script `TopoLa.m` uses the reciprocal scale. Its default value of 0.1 corresponds to $\lambda = 10$.

## Tutorials and datasets

| Experiment | Tutorial | Data |
| --- | --- | --- |
| Single-cell clustering | [SIMLR, scGNN and Seurat](Clustering_of_scRNA-seq_data/) | [30 scRNA-seq datasets](https://drive.google.com/file/d/1k3AD1tdELfYM1xXs9jjhKJ6nb1pu71As/view?usp=share_link) |
| Rare cell identification | [SCA](Rare_cell_identification/) | [Rare cell datasets](https://drive.google.com/file/d/1IEqq16XulvrirYL-oCGPbfRIzFz3OMS3/view?usp=share_link) |
| Spatial transcriptomics | [GraphST](Spatially_informed_clustering_of_ST/) | [Visium data](https://drive.google.com/file/d/1ZkwgNf5gaP4_jtfIkMTv0AUCbVV_-j0i/view?usp=share_link) and [Louvain graphs](https://drive.google.com/file/d/1hBFU2qnEGabZftdspcnUAFo3x1kLCWGI/view?usp=share_link) |
| Spatial transcriptomics | [IRIS](spatially_informed_clustering_with_the_integration_of_scRNA-seq_and_ST/) | [Cell type proportions](https://drive.google.com/file/d/1I4LIoFcd1kSP4SGpsNAMPumnROuz9N6A/view?usp=share_link) |
| Spatial multi-omics | [SpatialGlue and MultiGATE](Spatial_multi_omics/) | [Joint embeddings](Spatial_multi_omics/inputs/) and [training data](Spatial_multi_omics/README.md#retrain-the-upstream-models) |

The [reproduction guide](REPRODUCE.md) links each figure and table to its tutorial. To check the [reference results](results/) with Python 3.9 or later, run this command from the repository root.

```sh
python3 results/verify.py
```

## Issues

Please include the dataset, command, software versions and a small reproducible example when reporting a problem.
