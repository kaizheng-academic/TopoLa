"""Shared input paths, numeric utilities and the 50-neighbor vote."""
from pathlib import Path
import numpy as np, pandas as pd, sys, tempfile, subprocess, json, os
import concurrent.futures as cf
from scipy.sparse import csr_matrix,eye
from scipy.spatial import cKDTree
from scipy.optimize import linear_sum_assignment
from threadpoolctl import threadpool_limits
here=Path(__file__).resolve().parent
root=here
inputs=root/'inputs'
out=root/'runs'
names=sorted(f.stem for f in inputs.glob('151*.npz'))
def get(f): return dict(np.load(f,allow_pickle=False))
def save(f,**d):
    with f.open('xb') as h: np.savez_compressed(h,**d)
def vote(y,nn,k):
    z=y[nn]
    freq=np.eye(k,dtype=np.int16)[z].sum(1)
    return z[np.arange(len(y)),np.take_along_axis(freq,z,axis=1).argmax(1)]
