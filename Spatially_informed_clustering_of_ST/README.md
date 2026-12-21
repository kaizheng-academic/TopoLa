# Spatial transcriptomics

## Datasets

We evaluated GraphST and IRIS separately on 12 sections of the human dorsolateral prefrontal cortex (DLPFC). See the [reproduction guide](../REPRODUCE.md) for installation instructions.

## Tutorials

| Method | Input | Results |
| --- | --- | --- |
| [GraphST with mclust](mclust/) | Three 20-dimensional representations per section | [Figure 4](../results/DLPFC.csv) |
| [GraphST with Louvain](Louvain/) | Stored spot graphs | [Additional analysis](../results/GraphST_Louvain_replay.csv) |
| [IRIS](../spatially_informed_clustering_with_the_integration_of_scRNA-seq_and_ST/) | Proportions of 44 cell types per spot | [Figure 5](../results/DLPFC.csv) |

The [GraphST data archive](https://drive.google.com/file/d/1w1Ghtt7mq5qHvD6DQ-vJKLTKvZ-oxrpz/view?usp=sharing) is also available. For the individual downloads, see the [mclust data](mclust/data/) and [Louvain data](Louvain/data/) pages.
