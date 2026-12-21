# GraphST+TopoLa with Louvain

## Overview

This additional analysis compares Louvain clustering on the original GraphST graphs and the graphs after applying TopoLa. For Figure 4, see [GraphST with mclust](../mclust/).

## Installation

Install the [Python dependencies](../../../requirements.txt) and a C++17 compiler. The Python script compiles the Louvain implementation locally.

## Datasets

Extract the [GraphST graphs](data/) into `data/` or set `TOPOLA_ST_DATA` to the directory containing the `.mat` files.

## How to use `demo.py`

Run the example for section 151509 from this directory.

```sh
python3 demo.py --slice 151509
```

Omit `--slice 151509` to process all 12 sections. The script uses a scale of 0.0001 and saves assignments, scores and a JSON summary in `runs/`. The earlier [MATLAB example](demo.m) runs a single workflow.

## Results

The [12-section comparison](../../../results/GraphST_Louvain_replay.csv) gives mean relative changes of 21.97% for ARI and 4.25% for NMI. The manuscript reports 20.9% and 4.3%, respectively. We could not reproduce those percentages exactly from the stored graphs.

In the JSON summary, fields ending in `mean_slice_pct` average the percentage changes across sections. Fields ending in `relative_change_pct` give the percentage change between the two means.
