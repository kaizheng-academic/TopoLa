# Single-cell clustering

## Datasets

SIMLR, scGNN and Seurat use the same [30 scRNA-seq datasets](SIMLR+TopoLa/data/). Extract the files once and set `TOPOLA_DATA` to the directory containing the `.mat` files. You can also place the files in the `data/` directory of each method.

## Tutorials

| Method | Input to TopoLa | Results |
| --- | --- | --- |
| [SIMLR+TopoLa](SIMLR+TopoLa/) | Cell similarity matrix | [Figure 2a–c](../results/SIMLR.csv) |
| [scGNN+TopoLa](scGNN+TopoLa/) | Directed 10-nearest-neighbor graph | [Figure 2d–f](../results/scGNN.csv) |
| [Seurat+TopoLa](Seurat+TopoLa/) | Shared nearest neighbor graph | [Supplementary Table 3](../results/Seurat.csv) |

Each tutorial explains how to construct the graph and compare clustering results with and without TopoLa. For a precomputed SIMLR or scGNN graph, use the [MATLAB example](demo.m) in this directory. Save the graph `A`, the method name `method` and the penalty `lambda_TopoLa` in `input.mat`. Set `method` to `SIMLR` or `scGNN`. The example writes both sets of cluster assignments to `Louvain_results.mat`.
