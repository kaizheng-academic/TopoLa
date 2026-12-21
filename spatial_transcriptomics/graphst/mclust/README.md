# GraphST+TopoLa with mclust

## Overview

For Figure 4, we clustered 20-dimensional GraphST representations with the EEE model in mclust. TopoLa uses neighborhood agreement and local profiles to update the posterior probabilities. Both runs use the same 50-neighbor majority vote.

## Installation

Follow the [spatial installation instructions](../../../REPRODUCE.md#installation-for-the-spatial-experiments) to install the Python dependencies and mclust.

## Datasets

The repository includes [three GraphST representations](../../../src/spatial/inputs/) for each of 12 DLPFC sections. The first contributes 60 initializations and the other two contribute 20 each. We grouped the 100 initializations into 20 groups of five per section.

## How to use `demo.py`

Run the first group for section 151509 from this directory.

```sh
python3 demo.py --slice 151509 --first-group
```

Omit both options to run all groups on all sections. The script saves scores and assignments in `src/spatial/runs/` under the repository root. For the first group on section 151509, ARI increased from 0.4625 to 0.5745.

See the [group scores](../../../results/GraphST_groups.csv), [initialization schedule](../../../src/spatial/benchmark.py), [posterior updates](../../../src/spatial/refine.py) and [adaptive weights](../../../src/spatial/rank_feedback.py).

## Train GraphST

Install [GraphST](https://github.com/JinmiaoChenLab/GraphST/tree/d62b0b7b6cd38ee285f3ac8cd67b7341a10bcc74), Scanpy, PyTorch and scikit-learn. Extract the [Visium data](data/) into `data/<section>/` and run the following example from this directory.

```sh
python3 upstream.py 151509 --seed 41
```

The training example writes a new representation to `runs/` in this directory. The clustering example uses the supplied representations for both runs.
