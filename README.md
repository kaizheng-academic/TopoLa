# TopoLa
## TopoLa: A Universal Framework to Enhance Cell Representations for Single-cell and Spatial Omics through Topology-encoded Latent Network Geometry

<p align="center">
<img src="https://github.com/kaizheng-academic/TopoLa/blob/main/src/TopoLa.png" width="400" />
</p>
TopoLa uses shared neighborhoods and higher-order connections to refine a matrix with one row per cell or spatial spot. TopoLa distance (TLd) scores the relationships between rows. TopoConv aggregates rows using these scores and preserves the input dimensions.

**[Reproduce the manuscript results](REPRODUCE.md)** · [Paired scores and verification](results/) · [Spatial multi-omics](Spatial_multi_omics/)

Run `python3 results/verify.py` from the repository root to recalculate the reported changes with the Python standard library. The four study settings are single-cell clustering, rare-cell identification, spatial transcriptomics and spatial multi-omics.

## Description
* The original MATLAB script `TopoLa.m` reads `input.mat` and writes `output.mat`.
* The “Clustering_of_scRNA-seq_data” folder contains resources related to the task of clustering scRNA-seq data, including data, code, and tutorials.
* The "Rare_cell_identification” folder contains resources related to the task of rare cell identification, including data, code, and tutorials.
* The “Single_cell_multi_batch_integration” folder contains resources related to the task of single cell multi-batch integration, including data, code, and tutorials.
* The “Single_cell_multi_omics_integration” folder contains resources related to the task of single cell multi-omics integration, including data, code, and tutorials.
* The “Spatially_informed_clustering_of_ST” folder contains resources related to the task of spatially informed clustering of ST, including data, code, and tutorials.
* The “spatially_informed_clustering_with_the_integration_of_scRNA-seq_and_ST” folder contains resources related to the task of spatially informed clustering with the integration of scRNA-seq and ST, including data, code and tutorials.
* The “Vertical_integration_of_multiple_tissue_slices_of_ST” folder contains the original vertical integration example.


The "TopoLa.m" has been run successfully on Operating systems:
* macOS Sonoma 14.1.2
* Ubuntu 18.04.6 LTS
* Windows 10

The functions [topoconv.m](topoconv.m) and [topola.py](topola.py) use the manuscript penalty λ directly. The original file-based script below uses the reciprocal parameter, so its default 0.1 corresponds to λ = 10.

## How to use `TopoLa`

To directly use TopoLa.m, you can run the following code:
```matlab
matlab -r TopoLa
```
You need to provide the “input.mat” file (with the variable saved as “A”) in the directory where “TopoLa.m” is being run to store your matrix. After execution, the enhanced network will be exported as “output.mat” in the current directory. Click [here](https://drive.google.com/file/d/1Cl9BmLQS7zJ8SlkF1OxHuargU5fbUNFi/view?usp=share_link) to download an example of “input.mat”.


The seven original tutorials and dataset links are listed below. Use the [reproduction guide](REPRODUCE.md) for the current benchmark commands.
| Biological research       | Related tutorials                                        | Dataset                                                                                     |
| :------------------------ | :------------------------------------------------------ | :------------------------------------------------------------------------------------------- |
| clustering scRNA-seq data | [link](https://github.com/kaizheng-academic/TopoLa/tree/main/Clustering_of_scRNA-seq_data/)   | [link](https://drive.google.com/file/d/1k3AD1tdELfYM1xXs9jjhKJ6nb1pu71As/view?usp=share_link) |
| Single-cell multi-batch integration      | [link](https://github.com/kaizheng-academic/TopoLa/tree/main/Single_cell_multi_batch_integration)             | [link](https://drive.google.com/file/d/1__se85Ru86rS7By4Zwvbel5VinEDPlmj/view?usp=share_link) |
| Single-cell multi-omic integration    | [link](https://github.com/kaizheng-academic/TopoLa/tree/main/Single_cell_multi_omics_integration)                 | [link](https://drive.google.com/file/d/1eJL_wYf0y8QEsw1BmmeWQFuhmdKUPbQp/view?usp=share_link) |
| Rare cell identification      | [link](https://github.com/kaizheng-academic/TopoLa/tree/main/Rare_cell_identification)  | [link](https://drive.google.com/file/d/1IEqq16XulvrirYL-oCGPbfRIzFz3OMS3/view?usp=share_link) |
| Spatially informed clustering of ST    | [link](https://github.com/kaizheng-academic/TopoLa/tree/main/Spatially_informed_clustering_of_ST)         | [link](https://drive.google.com/file/d/1w1Ghtt7mq5qHvD6DQ-vJKLTKvZ-oxrpz/view?usp=sharing) |
| Vertical integration of multiple tissue slices  | [link](https://github.com/kaizheng-academic/TopoLa/tree/main/Vertical_integration_of_multiple_tissue_slices_of_ST)      | [link](https://drive.google.com/file/d/1kWJk51UGe2QyLd7tOf_rBvwlcx7iXIRt/view?usp=sharing) |
| Spatially informed clustering with the integration of scRNA-seq and ST | [link](https://github.com/kaizheng-academic/TopoLa/tree/main/spatially_informed_clustering_with_the_integration_of_scRNA-seq_and_ST)  | [link](https://drive.google.com/file/d/1I4LIoFcd1kSP4SGpsNAMPumnROuz9N6A/view?usp=share_link) |



# Issues
We warmly welcome all feedback, bug reports, and suggestions! When raising issues, please ensure they include a detailed and reproducible example for easier troubleshooting.
