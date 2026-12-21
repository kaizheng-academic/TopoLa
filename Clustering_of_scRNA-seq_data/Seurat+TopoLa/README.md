# Seurat SNN + TopoLa

Use the [single-cell MAT files](../SIMLR+TopoLa/data/) in `data/` or set `TOPOLA_DATA`. Run from this directory with R, Seurat v5, SeuratObject, Matrix, R.matlab, aricode, cluster, magrittr, future, ggplot2, tidyr and cowplot.

```sh
TOPOLA_DATASET=Biase Rscript --vanilla demo.R
```

Omit `TOPOLA_DATASET` to process all files. Both arms use seed 42. The [settings table](settings.csv) maps file names to display names and gives the baseline resolution (`resolution`), the TopoLa scale (`scale`) and the enhanced resolution (`enhanced_resolution`). The linear solve uses the reciprocal of the scale as its ridge penalty. The original experiment chose the scale by reference ARI among powers of ten from −10 through 4 on these datasets. The demo uses the recorded settings directly and rounds results to four decimals before aggregation as in Supplementary Table 3.

Set `TOPOLA_RESUME=1` to resume completed enhanced datasets from the same inputs. Use a fresh `runs/` directory when changing inputs. Compare `runs/Result.csv` against [the 30 published pairs](../../results/Seurat.csv).
