# SIMLR + TopoLa

Run MATLAB from this directory. Download [single_cell.rar](https://drive.google.com/file/d/1k3AD1tdELfYM1xXs9jjhKJ6nb1pu71As/view?usp=share_link) and extract the 30 MAT files into `data/` or set `TOPOLA_DATA` to the extracted folder. Each file contains genes by cells in `in_X` and reference types in `labs`. The scGNN [manifest](../scGNN+TopoLa/manifest.csv) lists the input hashes.

```matlab
setenv('TOPOLA_DATASET','Biase')
demo
```

Clear `TOPOLA_DATASET` with `setenv('TOPOLA_DATASET','')` for all 30 datasets. We used MATLAB R2025a with Statistics and Machine Learning Toolbox. MATLAB fallbacks are included for `Kbeta` and `projsplx_c`. To use native helpers, compile the bundled C and C++ sources in `src` with `mex` for your own platform.

SIMLR learns one final affinity S using the reference class count. Both branches share S. The enhanced branch applies TopoLa exactly once after learning S. Both use weighted Louvain at resolution 1. The grid comprises powers of ten from −9 through 9. Selection maximizes mean reference ARI over seeds 0–4. Ties within 1e-12 favor the exponent closest to zero, then the smaller exponent. NMI uses geometric entropy normalization and the same partitions. These scores use the selection data.

`runs/` contains per-dataset grids and selected partitions, plus `Result.csv`. The checked-in [reference table](Result.csv) stays separate. Use `SIMLR_Louvain_lambda(X,c,lambda,1,0:4)` with cells by genes for a fixed penalty, or pass [] for the baseline. The older `src/SIMLR_TopoLa.m` is kept for compatibility.
