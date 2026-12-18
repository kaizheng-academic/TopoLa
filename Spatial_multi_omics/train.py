"""Fit the upstream model and export the paired clustering input."""
import argparse
import csv
from pathlib import Path
import anndata as ad
import numpy as np
import pandas as pd
from multigate import TORCH_RUN_SPECS, train_multigate_torch, resolve_device

root = Path(__file__).resolve().parent

def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('method',choices=['MultiGATE','SpatialGlue'])
    parser.add_argument('dataset',choices=sorted(TORCH_RUN_SPECS))
    parser.add_argument('--device',default='cpu',choices=['cpu','mps','auto'])
    parser.add_argument('--force',action='store_true')
    a = parser.parse_args()
    with (root/'settings.csv').open() as f:
        row = next(r for r in csv.DictReader(f) if r['id']==a.dataset and r['method']==a.method)
    if a.method == 'SpatialGlue':
        from spatialglue_train import train_spatialglue as train
    else:
        train = train_multigate_torch
    spec = TORCH_RUN_SPECS[a.dataset]
    path, log = train(spec, device=resolve_device(a.device), epochs_override=int(row['epochs']),
                      force=a.force)
    if path is None:
        raise RuntimeError(log)
    obj = ad.read_h5ad(path)
    X = np.asarray(obj.obsm[row['embedding']])
    labels = obj.obs[row['label']]
    if labels.isna().any() or not np.isfinite(X).all() or len(labels)!=len(X):
        raise ValueError('Incomplete embedding or labels')
    y = pd.Categorical(labels.astype(str)).codes.astype(np.int32)
    dst = root/'trained'
    dst.mkdir(exist_ok=True)
    np.savez_compressed(dst/(a.method+'_'+a.dataset+'.npz'), X=X, y=y)
    print(a.method,a.dataset,X.shape)

if __name__=='__main__':
    main()
