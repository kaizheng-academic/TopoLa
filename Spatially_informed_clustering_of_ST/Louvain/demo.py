#!/usr/bin/env python3
from __future__ import annotations

import argparse
import csv
import ctypes
import json
import time
from pathlib import Path

import numpy as np
from scipy.io import loadmat
from scipy.linalg import eigh
from sklearn.metrics import adjusted_rand_score, normalized_mutual_info_score


ROOT = Path(__file__).resolve().parent
import os
DATA_DIR = Path(os.environ.get('TOPOLA_ST_DATA',ROOT/'data'))
RESULT_DIR = ROOT / "runs"
LIB_PATH = ROOT / "runs" / "libgithub_louvain.so"
LAMBDA = 1e-4


def load_library():
    import subprocess, sys, os
    LIB_PATH.parent.mkdir(parents=True,exist_ok=True)
    src = ROOT / 'src/github_louvain_core.cpp'
    if not LIB_PATH.exists() or LIB_PATH.stat().st_mtime < src.stat().st_mtime:
        subprocess.run([os.getenv('CXX','c++'),'-O3','-std=c++17','-fPIC',
                        '-dynamiclib' if sys.platform=='darwin' else '-shared',
                        str(src),'-o',str(LIB_PATH)],check=True)
    lib = ctypes.CDLL(str(LIB_PATH))
    func = lib.github_louvain
    func.argtypes = [
        np.ctypeslib.ndpointer(dtype=np.float64, ndim=2, flags="C_CONTIGUOUS"),
        ctypes.c_int,
        np.ctypeslib.ndpointer(dtype=np.int32, ndim=1, flags="C_CONTIGUOUS"),
        ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_int),
    ]
    func.restype = ctypes.c_int
    return func


def cluster(func, adjacency: np.ndarray):
    adjacency = np.ascontiguousarray(adjacency, dtype=np.float64)
    n = adjacency.shape[0]
    communities = np.empty(n, dtype=np.int32)
    modularity = ctypes.c_double()
    iterations = ctypes.c_int()
    status = func(
        adjacency,
        n,
        communities,
        ctypes.byref(modularity),
        ctypes.byref(iterations),
    )
    if status != 0:
        raise RuntimeError(f"GitHub Louvain core failed with status {status}")
    return communities, modularity.value, iterations.value


def topola_equivalent(adjacency: np.ndarray, lam: float) -> np.ndarray:
    # TopoLa.m: C=(1/lambda*I+A'*A)\\(A'*A); Matrix=C*A.
    # The GitHub DLPFC matrices are real symmetric, so the eigenspace form below
    # is mathematically identical and avoids two extra dense matrix products.
    values, vectors = eigh(
        adjacency,
        overwrite_a=True,
        check_finite=False,
        driver="evd",
    )
    alpha = 1.0 / lam
    filtered = values**3 / (alpha + values**2)
    out = (vectors * filtered) @ vectors.T
    return np.ascontiguousarray((out + out.T) * 0.5, dtype=np.float64)


def metrics(pred: np.ndarray, labels: np.ndarray):
    return {
        "ARI": float(adjusted_rand_score(labels, pred)),
        "NMI": float(
            normalized_mutual_info_score(labels, pred, average_method="geometric")
        ),
        "clusters": int(np.unique(pred).size),
    }


def run_one(func, mat_path: Path):
    started = time.time()
    payload = loadmat(mat_path)
    adjacency = np.ascontiguousarray(payload["A"], dtype=np.float64)
    labels = np.asarray(payload["lab"]).reshape(-1)
    if adjacency.shape[0] != labels.size:
        raise ValueError(f"Shape mismatch for {mat_path.name}")

    t0 = time.time()
    baseline_pred, baseline_q, baseline_iter = cluster(func, adjacency)
    baseline_time = time.time() - t0
    baseline = metrics(baseline_pred, labels)

    t0 = time.time()
    topola = topola_equivalent(adjacency, LAMBDA)
    topola_transform_time = time.time() - t0
    del adjacency

    t0 = time.time()
    topola_pred, topola_q, topola_iter = cluster(func, topola)
    topola_cluster_time = time.time() - t0
    topola_metrics = metrics(topola_pred, labels)

    row = {
        "slice_id": mat_path.stem,
        "n_spots": int(labels.size),
        "lambda": LAMBDA,
        "baseline_ARI": baseline["ARI"],
        "topola_ARI": topola_metrics["ARI"],
        "delta_ARI": topola_metrics["ARI"] - baseline["ARI"],
        "baseline_NMI": baseline["NMI"],
        "topola_NMI": topola_metrics["NMI"],
        "delta_NMI": topola_metrics["NMI"] - baseline["NMI"],
        "baseline_clusters": baseline["clusters"],
        "topola_clusters": topola_metrics["clusters"],
        "baseline_modularity": baseline_q,
        "topola_modularity": topola_q,
        "baseline_iterations": baseline_iter,
        "topola_iterations": topola_iter,
        "baseline_runtime_sec": baseline_time,
        "topola_transform_runtime_sec": topola_transform_time,
        "topola_cluster_runtime_sec": topola_cluster_time,
        "total_runtime_sec": time.time() - started,
    }
    np.savez_compressed(
        RESULT_DIR / f"{mat_path.stem}_partitions.npz",
        labels=labels,
        baseline=baseline_pred,
        topola=topola_pred,
    )
    return row


def write_rows(rows):
    RESULT_DIR.mkdir(parents=True, exist_ok=True)
    path = RESULT_DIR / "E3_GraphST_Louvain_pairwise_metrics.csv"
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0].keys()))
        writer.writeheader()
        writer.writerows(rows)

    summary = {
        "n_slices": len(rows),
        "lambda": LAMBDA,
        "baseline_ARI_mean": float(np.mean([r["baseline_ARI"] for r in rows])),
        "topola_ARI_mean": float(np.mean([r["topola_ARI"] for r in rows])),
        "ARI_delta_mean": float(np.mean([r["delta_ARI"] for r in rows])),
        "ARI_mean_slice_pct": float(np.mean([100 * (r["topola_ARI"] / r["baseline_ARI"] - 1) for r in rows])),
        "ARI_relative_change_pct": float(
            100
            * (
                np.mean([r["topola_ARI"] for r in rows])
                / np.mean([r["baseline_ARI"] for r in rows])
                - 1
            )
        ),
        "baseline_NMI_mean": float(np.mean([r["baseline_NMI"] for r in rows])),
        "topola_NMI_mean": float(np.mean([r["topola_NMI"] for r in rows])),
        "NMI_delta_mean": float(np.mean([r["delta_NMI"] for r in rows])),
        "NMI_mean_slice_pct": float(np.mean([100 * (r["topola_NMI"] / r["baseline_NMI"] - 1) for r in rows])),
        "NMI_relative_change_pct": float(
            100
            * (
                np.mean([r["topola_NMI"] for r in rows])
                / np.mean([r["baseline_NMI"] for r in rows])
                - 1
            )
        ),
        "github_commit": "ce4b658bfc87a4f334abacdd14848014baeceeb0",
        "algorithm_source": [
            "Louvain/src/TopoLa.m",
            "Louvain/src/cluster_jl_cpp.m",
            "Louvain/src/jl_clust.cpp",
            "Louvain/src/jl_mnew.cpp",
            "Louvain/src/louvain.m",
            "Louvain/src/Cal_ARI.m",
            "Louvain/src/Cal_NMI.m",
        ],
    }
    (RESULT_DIR / "E3_GraphST_Louvain_summary.json").write_text(
        json.dumps(summary, indent=2), encoding="utf-8"
    )
    return path, summary


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--slice", action="append", help="Run one or more slice IDs")
    args = parser.parse_args()
    RESULT_DIR.mkdir(parents=True, exist_ok=True)
    func = load_library()
    paths = sorted(DATA_DIR.glob("*.mat"))
    if args.slice:
        wanted = set(args.slice)
        paths = [p for p in paths if p.stem in wanted]
    if not paths:
        raise SystemExit("No input MAT files selected")

    rows = []
    for path in paths:
        print(f"[{time.strftime('%H:%M:%S')}] starting {path.stem}", flush=True)
        row = run_one(func, path)
        rows.append(row)
        print(
            f"[{time.strftime('%H:%M:%S')}] {path.stem}: "
            f"ARI {row['baseline_ARI']:.4f}->{row['topola_ARI']:.4f}; "
            f"NMI {row['baseline_NMI']:.4f}->{row['topola_NMI']:.4f}; "
            f"{row['total_runtime_sec']:.1f}s",
            flush=True,
        )
    path, summary = write_rows(rows)
    print(path)
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
