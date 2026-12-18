# Reference results

Run `python3 results/verify.py` from the root. This check runs offline with the standard library. It reads stored measurements and repeats the parameter selection and aggregation for the supported tables. The [workflow guide](../REPRODUCE.md) explains how to recompute assignments.

| Files | Unit and interpretation |
|---|---|
| `SIMLR_seeds.csv`, `SIMLR.csv` | 30 datasets × 20 graph settings × five Louvain seeds. Slot 0 denotes the baseline. Slots 1 through 19 represent powers of ten from −9 through 9. |
| `scGNN_select.csv`, `scGNN_seeds.csv`, `scGNN.csv` | 3,000 selection rows and 300 evaluation rows. The latter contain the original graph and the chosen graph under seeds 5–9. |
| `Seurat.csv` | Thirty pairs rounded as in Supplementary Table 3. See [the method settings](../Clustering_of_scRNA-seq_data/Seurat+TopoLa/settings.csv) for the archive names. |
| `GraphST_groups.csv`, `IRIS_groups.csv` | One row per pair for GraphST and one per arm for IRIS. Group selection uses five starts per arm. |
| `DLPFC.csv` | Slice averages for the box plots and separate first-group values for the tissue maps. |
| `GraphST_Louvain_replay.csv` | Separate [stored graph comparison](../Spatially_informed_clustering_of_ST/Louvain/), with its own numerical scope. |
| `spatial_multiomics.csv` | Four datasets × two upstream models, each evaluated with both mclust and Louvain. The two scale columns use the reciprocal convention. |

The two NMI conventions in the single-cell files are intentional. SIMLR uses the geometric normalization. scGNN uses the arithmetic normalization and also records the geometric variant for inspection.
