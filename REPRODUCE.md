# Reproduce the TopoLa benchmarks

Start at the repository root. Python 3.9 or newer can verify the archived tables without any third-party packages.

```sh
python3 results/verify.py
```

The verifier checks the paired Louvain scores for 30 datasets per method, all 240 GraphST and 480 IRIS pairs of selected starts, and the scores used for the displayed tissue maps. It recalculates the aggregate changes for the Seurat and spatial multi-omic tables. For each metric it computes 100 × (enhanced − baseline) / baseline for each dataset or slice and then averages those percentages. The denominator retains its sign. For a slice with multiple groups, it first averages the scores within that slice.

| Experiment | Data and entry point | Reference scores |
|---|---|---|
| SIMLR, Fig. 2a–c | [Learn S, filter it once and run paired Louvain](Clustering_of_scRNA-seq_data/SIMLR+TopoLa/) | [30 datasets](results/SIMLR.csv) |
| scGNN, Fig. 2d–f | [Preprocess, train, build the directed graph and run Louvain](Clustering_of_scRNA-seq_data/scGNN+TopoLa/) | [30 datasets](results/scGNN.csv) |
| Seurat v5, Supplementary Table 3 | [Run both R workflows](Clustering_of_scRNA-seq_data/Seurat+TopoLa/) | [30 datasets](results/Seurat.csv) |
| SCA, Fig. 3 | [Original rare-cell tutorial](Rare_cell_identification/) | Separate workflow |
| GraphST, Fig. 4 | [EEE posterior updates and 50-neighbor vote](Spatially_informed_clustering_of_ST/mclust/) | [20 groups per section](results/GraphST_groups.csv) |
| GraphST, additional analysis | [Louvain on stored graphs](Spatially_informed_clustering_of_ST/Louvain/) | [Independent replay](results/GraphST_Louvain_replay.csv) |
| IRIS, Fig. 5 | [Hartigan–Wong transfers with fixed-count merges and splits](spatially_informed_clustering_with_the_integration_of_scRNA-seq_and_ST/) | [40 groups per section](results/IRIS_groups.csv) |
| SpatialGlue and MultiGATE, Fig. 6 and Supplementary Tables 6–8 | [Training, graph filtering, mclust and Louvain](Spatial_multi_omics/) | [8 method–dataset pairs](results/spatial_multiomics.csv) |

## Run the spatial experiments

Use a Python environment with [the replay dependencies](requirements.txt) and R with mclust. The IRIS update also needs GNU Fortran and a system C compiler. The replay environment used R 4.5.3 and mclust 6.1.2. The Seurat check used Seurat 5.4.0, R.matlab 3.7.0 and aricode 1.0.3. Run the following from the repository root.

```sh
python3 -m pip install -r requirements.txt
Rscript -e 'install.packages("mclust", repos="https://cloud.r-project.org")'
python3 Spatially_informed_clustering_of_ST/mclust/demo.py --slice 151509 --first-group
python3 spatially_informed_clustering_with_the_integration_of_scRNA-seq_and_ST/demo.py --slice 151672 --first-group
python3 Spatial_multi_omics/demo.py
python3 results/verify.py --e4 Spatial_multi_omics/runs/selected.csv
```

For all DLPFC slices and groups, omit both `--slice` and `--first-group`. Set `FC` to the path of gfortran when it is outside PATH. The two DLPFC methods take independent inputs. Their shared [runner](src/spatial/benchmark.py) creates the R initializations and evaluates predictions after selection. [DLPFC.csv](results/DLPFC.csv) contains separate columns for means and the first group used for the figures. Repeated starts measure sensitivity to initialization. The sections come from three donors. Development included comparisons against annotations.

The frozen inputs let you run the clustering and evaluation code directly. They contain numeric features, neighborhoods, positions, initial centers and evaluation codes. For the upstream steps, use the dataset links and training instructions in the method folders. Hardware, dependency versions and numerical backends can change individual partitions. The instructions cover clustering scores and assignments. The original figure artwork and UMAP layouts are separate from scoring.

## Parameter conventions

The reusable `topoconv.m` and `topola.py` implement σ³/(σ² + λ) directly for dense matrices. The legacy `TopoLa.m` script and the Seurat and spatial multi-omic runners use an inverse scale in their linear solve. Keep each parameter table with its corresponding runner. Each demo reads the final parameter values for its dataset. The original SIMLR, scGNN, Seurat and spatial multi-omic analyses used reference ARI to choose those values on the reported datasets. The scGNN seed split changes initialization only.

The original batch integration, single-cell multi-omic integration and vertical section integration directories are retained as supplementary tutorials. They serve different analyses from the paired spatial multi-omic benchmarks above.
