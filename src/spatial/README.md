# DLPFC inputs and clustering

## Overview

The [GraphST](../../Spatially_informed_clustering_of_ST/mclust/) and [IRIS](../../spatially_informed_clustering_with_the_integration_of_scRNA-seq_and_ST/) examples run independently on 12 sections of the human dorsolateral prefrontal cortex (DLPFC). Row indices refer to the spot order for each method.

## Datasets

Each section has a file in [`inputs/`](inputs/), such as `151509.npz`.

| Field | Contents |
| --- | --- |
| `g` | GraphST representation with 20 columns |
| `i` | IRIS proportions for 44 cell types after min–max scaling |
| `C` | Initial cluster centers for IRIS |
| `gxy` and `ixy` | Coordinates of the spots for each method |
| `K` | Reference number of spatial domains |
| `gnn` | Indices of the 50 neighbors used by GraphST |

The `rep_42_*` and `rep_43_*` files contain the two additional GraphST representations. The `inn_*` arrays store the 10 neighbors used by IRIS. The stored neighbor indices preserve the order of tied distances.

For GraphST, `rho` is the largest eigenvalue of $WW^{\mathsf{T}}$, where $W$ is the neighborhood matrix after row normalization. The IRIS example computes its kernel on the first run.

## Clustering and evaluation

The [clustering script](benchmark.py) uses the features, graph and supplied domain count to fit each model. After choosing a partition for each group of five initializations, it reads the integer reference labels from [`checks/`](checks/). It excludes spots with negative reference codes when computing ARI and NMI.

The script saves scores and cluster assignments in `runs/`. Each assignment file includes the first seed of its group in the file name. See the [reference results](../../results/) for the scores by section and group.

## IRIS implementation

[`build_iter.py`](build_iter.py) modifies the Hartigan–Wong transfer steps and compiles the shared library. The [original Fortran routine](vendor/kmns.f) comes from R 4.5.3. The modified routine retains the [original license](vendor/COPYING).
