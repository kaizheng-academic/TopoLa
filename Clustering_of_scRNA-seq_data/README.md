# Single-cell clustering

Each subdirectory contains its own runnable workflow. All three start from the same [MAT files](SIMLR+TopoLa/data/). Set `TOPOLA_DATA` to the extracted directory to share it across runs.

| Workflow | Input to TopoLa | Entry point |
|---|---|---|
| [SIMLR](SIMLR+TopoLa/) | Final symmetric similarity S | MATLAB `demo.m` |
| [scGNN](scGNN+TopoLa/) | Final directed 10-neighbor graph | Python training and MATLAB `demo.m` |
| [Seurat v5](Seurat+TopoLa/) | Shared-nearest-neighbor graph | `Rscript demo.R` |

The short `demo.m` in this directory accepts a precomputed graph for a single fixed scale. Use the method directories to rebuild the graphs and run the paired comparisons with the published settings.
