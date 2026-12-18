# GraphST with Louvain

Extract the [stored graphs](data/) into `data/`. Install the [Python requirements](../../requirements.txt) and a C++17 compiler. Run from this directory.

```sh
python3 demo.py --slice 151509
python3 demo.py
```

The Python runner builds the C++ implementation locally, applies the original inverse scale of 0.0001, and scores the baseline and enhanced partitions. `TOPOLA_ST_DATA` overrides the data directory. Output files go to `runs/`. The MATLAB demo is retained for the earlier single-arm tutorial.

In the [12-slice replay](../../results/GraphST_Louvain_replay.csv), the arithmetic means of the per-slice relative changes are 21.97% for ARI and 4.25% for NMI. The older 20.9% and 4.3% figures could not be recovered exactly from these files. The JSON fields ending in `relative_change_pct` compare the two means. The fields ending in `mean_slice_pct` average the slice percentages. For Fig. 4 use [the mclust workflow](../mclust/).
