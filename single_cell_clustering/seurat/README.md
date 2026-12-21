# Seurat+TopoLa

## Overview

For Supplementary Table 3, we compared Seurat v5 clustering on the original shared nearest neighbor graph and the graph after applying TopoLa.

## Installation

We used R 4.5.3, Seurat 5.4.0, R.matlab 3.7.0 and aricode 1.0.3. The scripts also use SeuratObject, Matrix, cluster, magrittr, future, ggplot2, tidyr and cowplot.

## Datasets

Download the [30 scRNA-seq datasets](data/). The `file_id` column in [`settings.csv`](settings.csv) gives the file name without the `.mat` extension. The `dataset` column gives the name used in the paper.

## How to use `demo.R`

Run the Biase example from this directory.

```sh
TOPOLA_DATASET=Biase Rscript --vanilla demo.R
```

To run all 30 datasets, omit `TOPOLA_DATASET=Biase`. Set `TOPOLA_RESUME=1` to skip completed TopoLa runs with the same inputs and settings. Use a fresh `runs/` directory when changing inputs.

The script writes `runs/Result.csv`. Compare the scores with the [reference results](../../results/Seurat.csv). We rounded each score to four decimal places before calculating the mean relative change.

## Parameters

Both runs use seed 42. The baseline uses `resolution`. The TopoLa run uses `enhanced_resolution` and a penalty of `1 / scale`. The scripts read these values from [`settings.csv`](settings.csv).

In the original experiment, we compared scales from $10^{-10}$ to $10^4$ in powers of ten and chose the scale with the highest ARI against each dataset’s reference labels.
