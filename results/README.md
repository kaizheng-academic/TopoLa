# Reference results

## How to use `verify.py`

Run this command from the repository root with Python 3.9 or later.

```sh
python3 results/verify.py
```

The script uses the Python standard library to check the recorded scores and calculate mean relative changes. The [reproduction guide](../REPRODUCE.md) explains how to rerun the clustering experiments.

## Single-cell clustering

| Method | Results | Recorded measurements |
| --- | --- | --- |
| [SIMLR+TopoLa](../Clustering_of_scRNA-seq_data/SIMLR+TopoLa/) | [30 datasets](SIMLR.csv) | [Scores by seed](SIMLR_seeds.csv) for 20 graph settings and five seeds per dataset |
| [scGNN+TopoLa](../Clustering_of_scRNA-seq_data/scGNN+TopoLa/) | [30 datasets](scGNN.csv) | [3,000 records for seeds 0–4](scGNN_select.csv) and [300 evaluation records for seeds 5–9](scGNN_seeds.csv) |
| [Seurat+TopoLa](../Clustering_of_scRNA-seq_data/Seurat+TopoLa/) | [Supplementary Table 3](Seurat.csv) | Paired scores rounded to four decimal places. See the [dataset identifiers](../Clustering_of_scRNA-seq_data/Seurat+TopoLa/settings.csv). |

In the SIMLR table, `lambda_id` 0 denotes the baseline. Values 1–19 correspond to penalties from $10^{-9}$ to $10^9$. The verifier uses the fixed penalty recorded for each dataset. SIMLR normalizes mutual information by the geometric mean of the entropies. scGNN uses the arithmetic mean and also records the geometric variant.

## Spatial transcriptomics

[`DLPFC.csv`](DLPFC.csv) gives the mean scores for each section and the first-group scores used for the tissue maps. Each group contains five initializations.

| Method | Results | Rows in the table |
| --- | --- | --- |
| GraphST with mclust | [20 groups per section](GraphST_groups.csv) | One row per group with ARI and NMI for both runs |
| IRIS | [40 groups per section](IRIS_groups.csv) | Separate rows for the baseline and TopoLa runs |
| GraphST with Louvain | [12 sections](GraphST_Louvain_replay.csv) | One row per section in the [additional analysis](../Spatially_informed_clustering_of_ST/Louvain/README.md#results) |

## Spatial multi-omics

[`spatial_multiomics.csv`](spatial_multiomics.csv) contains results for SpatialGlue and MultiGATE on four datasets. Each row gives scores for mclust and Louvain. The `mclust_lambda` and `louvain_lambda` columns record the scales used in [`settings.csv`](../Spatial_multi_omics/settings.csv). The penalty is the reciprocal of the scale.

## Mean relative change

For each dataset or section, the script calculates $100(t-b)/b$, where $b$ is the baseline score and $t$ is the score after applying TopoLa. It keeps the sign of $b$ and averages the percentages across datasets or sections. For sections with several groups, it first averages scores across groups within each section.
