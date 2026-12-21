# SCA+TopoLa

## Overview

<p align="center">
  <img src="../src/SCA_TopoLa.png" width="1000" alt="SCA and TopoLa workflow for rare cell identification" />
</p>

The rare cell example uses SCA to represent each cell with 50 components. It builds a graph with 15 neighbors per cell, applies TopoLa to the graph and uses Leiden clustering to identify small cell populations.

## Installation

Follow the [SCA installation instructions](https://github.com/bendemeo/shannonca?tab=readme-ov-file). The original example used Python 3.7.10 with scikit-learn 1.0.2, SciPy 1.7.3, NumPy 1.21.6 and Scanpy 1.7.3. The workflow also uses pandas, h5py, leidenalg, Matplotlib, seaborn and fbpca.

## Datasets

Extract the [20 rare cell datasets](data/) into `data/`. Keep the original HDF5 and CSV file names.

## How to use `demo.py`

The example calls `Leiden` as a function. In [`demo.py`](demo.py), replace `import src.Leiden_TopoLa as Leiden` with the following import from [`Leiden_TopoLa.py`](src/Leiden_TopoLa.py).

```python
from src.Leiden_TopoLa import leiden as Leiden
```

Run the example from this directory.

```sh
python3 demo.py
```

The script writes the dataset name, parameter values and F1 score for SCA+TopoLa to `Result.csv`.

## Parameters

The script uses `alpha = 1e-3` and `h = 0.05`. It marks a cell as rare if its predicted cluster contains fewer than 5% of all cells. It applies the same threshold to the annotated cell types and compares the two sets of rare cells using the F1 score.
