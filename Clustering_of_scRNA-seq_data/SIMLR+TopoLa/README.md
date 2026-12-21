# SIMLR+TopoLa

## Overview

SIMLR learns a cell similarity matrix $S$ from the expression matrix and the number of annotated cell types. For Figure 2a–c, we applied weighted Louvain clustering to $S$ and to $\mathrm{TopoLa}(S)$ at resolution 1.

## Installation

We used MATLAB R2025a with Statistics and Machine Learning Toolbox. The [source directory](src/) includes MATLAB implementations of `Kbeta` and `projsplx_c`. You can also compile the C and C++ implementations with `mex`.

## Datasets

Download the [30 scRNA-seq datasets](data/). Each `.mat` file contains a gene-by-cell matrix (`in_X`) and cell type labels (`labs`). The [manifest](../scGNN+TopoLa/manifest.csv) lists the file checksums.

## How to use `demo.m`

Open MATLAB in this directory and run the Biase example.

```matlab
setenv('TOPOLA_DATASET', 'Biase')
demo
```

To run all 30 datasets, clear the dataset name and run the script again.

```matlab
setenv('TOPOLA_DATASET', '')
demo
```

The script saves the cluster assignments and `runs/Result.csv`. Compare the scores with the [reference results](../../results/SIMLR.csv).

## Parameters

The script reads one penalty per dataset from [`settings.csv`](settings.csv). In the original experiment, we chose the penalty that gave the highest mean adjusted Rand index (ARI) over seeds 0–4, using the reference labels and powers of ten from $10^{-9}$ to $10^9$. We used the same labels and seeds for evaluation. Normalized mutual information (NMI) uses the geometric mean of the two entropies.

For a cell-by-gene matrix `X` and `c` cell types, call `SIMLR_Louvain_lambda(X,c,lambda,1,0:4)`. Pass `[]` in place of `lambda` for the baseline. The [earlier implementation](src/SIMLR_TopoLa.m) is available for compatibility.
