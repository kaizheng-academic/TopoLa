# scGNN + TopoLa

Run from this directory with MATLAB R2025a and Python 3.9. Use the [same expression matrices as SIMLR](../SIMLR+TopoLa/data/) in `data/` or set `TOPOLA_DATA`. The initial step checks each file against [manifest.csv](manifest.csv). Use a fresh directory for a new training run.

```sh
python3 -m pip install -r requirements.txt
git clone https://github.com/juexinwang/scGNN.git upstream
git -C upstream checkout 09ac50ba0a2bbf87535613a2d284872074804d02
python3 code/prepare.py Biase
python3 code/train.py quick
matlab -batch "demo"
```

Omit `Biase` to run all 30 datasets. Set `TOPOLA_PYTHON` to the absolute Python executable if MATLAB uses a different environment. The driver requires the pinned upstream revision, passes the current data loader explicitly and saves the graph before imputation. Training uses the CPU, seed 1, log-transformed counts for up to 2,000 variable genes, 500 feature-autoencoder epochs and two 20-epoch iterations in quick mode. Both arms share the resulting directed 10-neighbor graph. TopoLa acts once on that graph before symmetrization and positive-weight filtering for Louvain.

`demo.m` reads one fixed penalty per dataset from [settings.csv](settings.csv) and runs both graphs at resolution 1 with seeds 5–9. NMI uses the arithmetic mean of entropies. Compare `results/quick_direct_5/Result.csv` with the [paper scores](../../results/scGNN.csv). That directory also contains `per_seed.csv` and `summary.csv`.

The original experiment chose the penalty by mean reference ARI across seeds 0–4 among powers of ten from −9 through 9. The paired evaluation used different seeds on the same cells and annotations. The original downloadable SVD archive belongs to the earlier tutorial.
