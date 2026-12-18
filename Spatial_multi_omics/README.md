# SpatialGlue and MultiGATE

Run from this directory. The [settings](settings.csv) specify dataset IDs, reference domain counts, selected scales, embedding keys, label columns, device and training epochs. The eight compressed files in `inputs/` contain numeric joint embeddings `X` and integer evaluation labels `y` in matching row order.

```sh
python3 demo.py --method SpatialGlue --dataset spatialglue_human_lymph_node_A1
python3 demo.py
python3 ../results/verify.py --e4 runs/selected.csv
```

The first command runs one pair. The second runs both methods on four datasets, with both clustering algorithms. Add `--save-labels` to write assignments. Use `--grid` to repeat the retrospective reference-guided search over 13 powers of ten from −8 to 4, with results in `runs/grid.csv`. Each backend uses the candidate with maximal reference ARI, then NMI and AMI to break ties, followed by modularity for Louvain. These are selected results on the annotated datasets.

The input embedding is standardized. The first graph uses 15 cosine neighbors and exponential weights. With B = A Aᵀ, the linear system is (B + I / scale) Y = B X. The scripts preserve the original eight-significant-digit exchange format. R mclust uses model EEE with the supplied domain count. Louvain constructs a new weighted 10-neighbor graph at resolution 0.2 without the count. Both use seed 0.

## Retrain the upstream models

Install [training dependencies](requirements-training.txt) in a separate environment with `python3 -m pip install -r requirements-training.txt`. The training code uses PyTorch, Scanpy, AnnData and the dependencies of [SpatialGlue](https://github.com/JinmiaoChenLab/SpatialGlue/tree/7c976d811d27ace51ce47ae0ad94a068a7d222fa). MultiGATE uses the PyTorch implementation in `multigate.py`. Set `TOPOLA_E4_ROOT` to a directory containing the following inputs or place `external/` here.

- Check out [MultiGATE](https://github.com/cuhklinlab/MultiGATE/tree/7e846af5c5f5cf6a8f318dd432b68fc0752030d3) and SpatialGlue in `external/repos/MultiGATE` and `external/repos/SpatialGlue`. Populate the paired H5AD files under `MultiGATE/Reproduce/clustering` listed in `TORCH_RUN_SPECS`.
- For the lymph node, put GSM8195494_A1_LN.h5ad and GSM8195498_A1_LN_Protein.h5ad from [GSE263617](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE263617) under `external/data/E4_spatial_rna_protein/GEO_GSE263617/`. Put `adata_all_human_lymph_node_A1.h5ad` from the [SpatialGlue data archive](https://zenodo.org/records/10362607) under `external/data/E4_spatial_rna_protein/reference_benchmark/`.

```sh
python3 train.py SpatialGlue multigate_human_hippocampus --device cpu
python3 demo.py --inputs trained --method SpatialGlue --dataset multigate_human_hippocampus
```

Use `MultiGATE` as the method to run the other training path. Training used seed 2026 and the devices in the settings table. Numerical differences between CPU and MPS may affect the resulting partitions. Use `--force` to refit an existing training output.
