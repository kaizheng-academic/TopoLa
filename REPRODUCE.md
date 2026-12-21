# Reproduce the TopoLa experiments

Run the commands on this page from the repository root. When following an individual tutorial, switch to the method directory first.

## Tutorials

| Experiment | Tutorial | Reference results |
| --- | --- | --- |
| Figure 2a–c | [SIMLR+TopoLa](Clustering_of_scRNA-seq_data/SIMLR+TopoLa/) | [30 datasets](results/SIMLR.csv) |
| Figure 2d–f | [scGNN+TopoLa](Clustering_of_scRNA-seq_data/scGNN+TopoLa/) | [30 datasets](results/scGNN.csv) |
| Supplementary Table 3 | [Seurat+TopoLa](Clustering_of_scRNA-seq_data/Seurat+TopoLa/) | [30 datasets](results/Seurat.csv) |
| Figure 3 | [SCA+TopoLa](Rare_cell_identification/) | [F1 scores from the SCA+TopoLa example](Rare_cell_identification/README.md#how-to-use-demopy) |
| Figure 4 | [GraphST with mclust](Spatially_informed_clustering_of_ST/mclust/) | [20 groups per section](results/GraphST_groups.csv) |
| Additional GraphST analysis | [GraphST with Louvain](Spatially_informed_clustering_of_ST/Louvain/) | [12 sections](results/GraphST_Louvain_replay.csv) |
| Figure 5 | [IRIS+TopoLa](spatially_informed_clustering_with_the_integration_of_scRNA-seq_and_ST/) | [40 groups per section](results/IRIS_groups.csv) |
| Figure 6 and Supplementary Tables 6–8 | [SpatialGlue and MultiGATE](Spatial_multi_omics/) | [Four datasets per method](results/spatial_multiomics.csv) |

## Check the reference results

Use Python 3.9 or later. This command reads the [archived tables](results/) with the Python standard library.

```sh
python3 results/verify.py
```

The script checks the paired Louvain scores for SIMLR and scGNN, the 240 GraphST and 480 IRIS comparisons, and the scores for the tissue maps. It also recalculates the mean relative changes for Seurat and the spatial multi-omics experiments. The [results guide](results/) explains the calculation. Follow the SCA and GraphST with Louvain tutorials for their separate evaluations.

## Installation for the spatial experiments

We used R 4.5.3 and mclust 6.1.2. Install the [Python dependencies](requirements.txt) and the R package mclust.

```sh
python3 -m pip install -r requirements.txt
Rscript -e 'install.packages("mclust", repos="https://cloud.r-project.org")'
```

IRIS also requires GNU Fortran and a system C compiler. If `gfortran` is outside your `PATH`, set `FC` to its full path.

## Spatial transcriptomics

GraphST and IRIS use separate [inputs](src/spatial/) from 12 sections of the human dorsolateral prefrontal cortex (DLPFC) from three donors. Run the first group of five initializations for one section per method.

```sh
python3 Spatially_informed_clustering_of_ST/mclust/demo.py --slice 151509 --first-group
python3 spatially_informed_clustering_with_the_integration_of_scRNA-seq_and_ST/demo.py --slice 151672 --first-group
```

Omit both `--slice` and `--first-group` to run every group on all 12 sections. Repeated initializations measure how sensitive each method is to the starting partition. [`DLPFC.csv`](results/DLPFC.csv) gives the mean scores for each section and the first-group scores for the tissue maps.

## Spatial multi-omics

Run both clustering methods on the eight [joint embeddings](Spatial_multi_omics/inputs/), then check all 32 scores for the baseline and TopoLa runs.

```sh
python3 Spatial_multi_omics/demo.py
python3 results/verify.py --e4 Spatial_multi_omics/runs/selected.csv
```

These examples start from the supplied representations. The tutorials also describe how to prepare the inputs or train the upstream models. Hardware and software versions can affect individual partitions. The scripts save clustering assignments and scores. UMAP coordinates and figure layouts do not enter the score calculations.

## Parameters

[`topoconv.m`](topoconv.m) and [`topola.py`](topola.py) transform each singular value $\sigma$ to $\sigma^3/(\sigma^2+\lambda)$. [`TopoLa.m`](TopoLa.m), Seurat and the spatial multi-omics scripts use a scale equal to $1/\lambda$.

The SIMLR, scGNN, Seurat and spatial multi-omics examples read fixed values from their settings tables. In the original experiments, we used reference ARI on the reported datasets to choose these values. For scGNN, we used different seeds for parameter selection and evaluation on the same cells and annotations. We also compared the DLPFC results with reference annotations during development.
