# scGNN+TopoLa

## Overview

For Figure 2d–f, we used the directed 10-nearest-neighbor graph that scGNN produces before imputation. We applied TopoLa once to this graph. We then symmetrized each graph, retained positive weights and ran Louvain clustering at resolution 1.

## Installation

We used Python 3.9 and MATLAB R2025a. Run the following commands from this directory to install the [Python dependencies](requirements.txt) and check out the version of scGNN used in the experiment.

```sh
python3 -m pip install -r requirements.txt
git clone https://github.com/juexinwang/scGNN.git upstream
git -C upstream checkout 09ac50ba0a2bbf87535613a2d284872074804d02
```

If MATLAB uses a different Python environment, set `TOPOLA_PYTHON` to the full path of the Python executable.

## Datasets

Download the [30 scRNA-seq datasets](data/). The preparation script checks each file against [`manifest.csv`](manifest.csv). The [SVD archive](svd_archive/) belongs to the earlier tutorial.

## How to use `demo.m`

Run the Biase example from this directory.

```sh
python3 scripts/prepare.py Biase
python3 scripts/train.py quick
matlab -batch "demo"
```

To process all 30 datasets, omit `Biase` from the preparation command and repeat the training and clustering steps. The training script reuses existing graphs in `rebuild/quick/`. Use a fresh copy of the tutorial to train from scratch.

The script writes `Result.csv`, `per_seed.csv` and `summary.csv` to `results/quick_direct_5/`. Compare the scores with the [reference results](../../results/scGNN.csv).

## Parameters

In `quick` mode, scGNN runs on the CPU with seed 1. It uses log-transformed counts for up to 2,000 variable genes, trains the feature autoencoder for 500 epochs and runs two iterations of 20 epochs each.

The script reads one penalty per dataset from [`settings.csv`](settings.csv). In the original experiment, we chose the penalty that gave the highest mean ARI over seeds 0–4, using the reference labels and powers of ten from $10^{-9}$ to $10^9$. We evaluated both graphs on the same cells and labels with seeds 5–9. NMI uses the arithmetic mean of the two entropies.
