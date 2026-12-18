# Seurat SNN + TopoLa

Use the [single-cell MAT files](../SIMLR+TopoLa/data/) in `data/` or set `TOPOLA_DATA`. Run from this directory with R, Seurat v5, SeuratObject, Matrix, R.matlab, aricode, cluster, magrittr, future, ggplot2, tidyr and cowplot.

```sh
TOPOLA_DATASET=Biase Rscript --vanilla demo.R
```

Omit `TOPOLA_DATASET` to process all files. The baseline and enhanced scripts start at resolution 0.5 and increase it in steps of 0.2 if only one cluster is returned. The enhanced workflow scans powers of ten from −10 to 4 and maximizes reference ARI. The linear solve uses the reciprocal of that scale as its ridge penalty. Seed 42 is used throughout. See [settings.csv](settings.csv) for baseline resolution, selected scale and the mapping between filenames and display names. Results are rounded to four decimals before aggregation as in Supplementary Table 3.

Set `TOPOLA_RESUME=1` to resume completed enhanced datasets from the same inputs. Use a fresh `runs/` directory when changing inputs. Compare `runs/Result.csv` against [the 30 published pairs](../../results/Seurat.csv).
