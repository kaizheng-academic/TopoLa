from __future__ import annotations
import argparse
import csv
import math
import subprocess
import tempfile
from pathlib import Path
from typing import Any
import networkx as nx
import numpy as np
from scipy import sparse
from scipy.sparse.linalg import spsolve
from sklearn.neighbors import kneighbors_graph, NearestNeighbors
from sklearn.preprocessing import StandardScaler
from sklearn.metrics import adjusted_rand_score, normalized_mutual_info_score, adjusted_mutual_info_score
from scipy.optimize import linear_sum_assignment
from sklearn.metrics.cluster import contingency_matrix
from threadpoolctl import threadpool_limits
ROOT = Path(__file__).resolve().parent


def sanitize_embedding(embedding: np.ndarray) -> np.ndarray:
    emb = np.asarray(embedding, dtype=np.float64)
    if emb.ndim != 2:
        raise ValueError(f"embedding must be 2-D, got shape={emb.shape}")
    if emb.shape[0] < 3:
        raise ValueError(f"embedding has too few rows: {emb.shape}")
    finite = np.isfinite(emb)
    if not finite.all():
        col_means = np.nanmean(np.where(finite, emb, np.nan), axis=0)
        col_means = np.nan_to_num(col_means, nan=0.0, posinf=0.0, neginf=0.0)
        rows, cols = np.where(~finite)
        emb = emb.copy()
        emb[rows, cols] = col_means[cols]
    if emb.shape[1] > 128:
        emb = emb[:, :128]
    emb = StandardScaler(with_mean=True, with_std=True).fit_transform(emb)
    return np.nan_to_num(emb, nan=0.0, posinf=0.0, neginf=0.0)



def build_louvain_adjacency(embedding: np.ndarray, k_graph: int, *, graph_mode: str = "knn_exp") -> sparse.csr_matrix:
    n_obs = int(embedding.shape[0])
    if n_obs <= 1:
        return sparse.csr_matrix((n_obs, n_obs), dtype=np.float64)
    n_neighbors = min(int(k_graph), n_obs - 1)
    directed = kneighbors_graph(
        embedding,
        n_neighbors=n_neighbors,
        mode="distance",
        metric="cosine",
        include_self=False,
    ).tocsr()
    if directed.nnz:
        directed.data = np.exp(-directed.data.astype(np.float64))
    directed = directed.astype(np.float64).tocsr()
    directed.setdiag(0)
    directed.eliminate_zeros()
    if graph_mode == "knn_exp":
        adj = directed.maximum(directed.T)
    elif graph_mode == "mutual_knn_exp":
        adj = directed.minimum(directed.T)
    else:
        raise ValueError(f"unsupported graph_mode={graph_mode}")
    adj.setdiag(0)
    adj.eliminate_zeros()
    return adj.tocsr()



def sparse_fro_norm(matrix: sparse.spmatrix) -> float:
    mat = matrix.tocsr()
    return float(np.sqrt(np.square(mat.data).sum())) if mat.nnz else 0.0



def build_b_operator(a0: sparse.csr_matrix) -> tuple[sparse.csr_matrix, dict[str, Any]]:
    a0 = a0.astype(np.float64).tocsr()
    a0 = a0.maximum(a0.T)
    a0.setdiag(0)
    a0.eliminate_zeros()
    b = (a0 @ a0.T).astype(np.float64).tocsr()
    b = b.maximum(b.T)
    b.eliminate_zeros()
    return b, {
        "a0_nnz": int(a0.nnz),
        "b_nnz": int(b.nnz),
        "b_fro_norm": sparse_fro_norm(b),
        "b_diag_min": float(b.diagonal().min()) if b.shape[0] else 0.0,
        "b_diag_max": float(b.diagonal().max()) if b.shape[0] else 0.0,
    }



def exact_topola_c_times_embedding(
    b: sparse.csr_matrix,
    embedding: np.ndarray,
    *,
    lambda_value: float,
) -> tuple[np.ndarray, dict[str, Any]]:
    lambda_value = float(lambda_value)
    if lambda_value <= 0:
        raise ValueError("lambda must be positive")
    b = b.astype(np.float64).tocsr()
    rhs = b @ np.asarray(embedding, dtype=np.float64)
    system = b + sparse.eye(b.shape[0], format="csr", dtype=np.float64).multiply(1.0 / lambda_value)
    solved = spsolve(system.tocsc(), rhs)
    if solved.ndim == 1:
        solved = solved[:, None]
    enhanced = np.asarray(solved, dtype=np.float64)
    diag = {
        "dtopo_formula": "C @ embedding, C = solve((1/lambda) * I + A.T @ A, A.T @ A)",
        "dtopo_explicit_matrix": False,
        "topola_lambda": lambda_value,
        "system_nnz": int(system.nnz),
        "rhs_fro_norm": float(np.linalg.norm(rhs, ord="fro")),
        "solved_fro_norm": float(np.linalg.norm(solved, ord="fro")),
        "enhanced_fro_norm": float(np.linalg.norm(enhanced, ord="fro")),
        "enhanced_min": float(np.min(enhanced)) if enhanced.size else 0.0,
        "enhanced_max": float(np.max(enhanced)) if enhanced.size else 0.0,
    }
    return enhanced, diag



def build_weighted_knn_graph(embedding: np.ndarray, knn_k: int) -> nx.Graph:
    emb = StandardScaler().fit_transform(np.asarray(embedding, dtype=np.float64))
    n_obs = emb.shape[0]
    n_neighbors = min(int(knn_k) + 1, n_obs)
    nbrs = NearestNeighbors(n_neighbors=n_neighbors, metric="cosine")
    nbrs.fit(emb)
    distances, indices = nbrs.kneighbors(emb)
    graph = nx.Graph()
    graph.add_nodes_from(range(n_obs))
    scale = float(np.median(distances[:, 1:])) if n_neighbors > 1 else 1.0
    if not math.isfinite(scale) or scale <= 0:
        scale = 1.0
    for i in range(n_obs):
        for dist, j in zip(distances[i, 1:], indices[i, 1:]):
            j_int = int(j)
            if i == j_int:
                continue
            weight = float(np.exp(-float(dist) / scale))
            if graph.has_edge(i, j_int):
                if weight > graph[i][j_int]["weight"]:
                    graph[i][j_int]["weight"] = weight
            else:
                graph.add_edge(i, j_int, weight=max(weight, 0.0))
    return graph



def louvain_labels(graph: nx.Graph, *, resolution: float, seed: int, n_nodes: int) -> tuple[np.ndarray, float]:
    communities = nx.community.louvain_communities(
        graph,
        weight="weight",
        resolution=float(resolution),
        seed=int(seed),
    )
    labels = np.full(n_nodes, -1, dtype=np.int32)
    for idx, community in enumerate(communities):
        labels[list(community)] = idx
    missing = np.flatnonzero(labels < 0)
    if missing.size:
        start = int(labels.max(initial=-1)) + 1
        labels[missing] = np.arange(start, start + missing.size)
    try:
        modularity = float(nx.community.modularity(graph, communities, weight="weight", resolution=float(resolution)))
    except Exception:
        modularity = math.nan
    return labels, modularity


def cluster_matrix(x, backend, domains):
    if backend == 'louvain':
        graph = build_weighted_knn_graph(x, 10)
        return louvain_labels(graph, resolution=0.2, seed=0, n_nodes=len(x))
    with tempfile.TemporaryDirectory() as td:
        d = Path(td)
        np.savetxt(d/'embedding.csv', x, fmt='%.8g', delimiter=',')
        subprocess.run(['Rscript','--vanilla',str(ROOT/'cluster.R'),str(d/'embedding.csv'),
                        str(domains),str(d/'labels.csv'),str(d/'diag.csv'),'EEE','0','20'],
                       check=True)
        return np.loadtxt(d/'labels.csv',skiprows=1,dtype=int),0.0


def metrics(y, labels):
    cm = contingency_matrix(y,labels)
    idx = linear_sum_assignment(-cm)
    return dict(ARI=adjusted_rand_score(y,labels),
                NMI=normalized_mutual_info_score(y,labels),
                AMI=adjusted_mutual_info_score(y,labels),
                accuracy=cm[idx].sum()/len(y))


def precision(x):
    # The original backend read standardized embeddings written with eight significant digits.
    return np.char.mod('%.8g', sanitize_embedding(x)).astype(float)


def compare(row, args):
    name = row['method']+'_'+row['id']
    with np.load(args.inputs/(name+'.npz'),allow_pickle=False) as z:
        X = sanitize_embedding(z['X'])
        y = z['y']
    if len(y)!=len(X):
        raise ValueError(name+' row mismatch')
    operator,_ = build_b_operator(build_louvain_adjacency(X,15))
    results = []
    for backend in (['mclust','louvain'] if args.backend=='both' else [args.backend]):
        values = [10.**i for i in range(-8,5)] if args.grid else [float(row[backend+'_scale'])]
        for v in [None]+values:
            x = X if v is None else exact_topola_c_times_embedding(operator,X,lambda_value=v)[0]
            labels,mod = cluster_matrix(precision(x),backend,int(row['domains']))
            rec = dict(method=row['method'],dataset=row['dataset'],backend=backend,
                       scale='baseline' if v is None else v,**metrics(y,labels),modularity=mod)
            results.append(rec)
            if args.save_labels:
                np.savetxt(args.out/(name+'_'+backend+'_'+str(rec['scale'])+'.txt'),labels,fmt='%d')
        best = max([r for r in results if r['backend']==backend and r['scale']!='baseline'],
                   key=lambda r: (r['ARI'],r['NMI'],r['AMI'],r['modularity']))
        for r in results:
            if r['backend']==backend:
                r['selected'] = int(r is best)
        print(name,backend,best['scale'],round(best['ARI'],6),flush=True)
    return results


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--inputs',type=Path,default=ROOT/'inputs')
    parser.add_argument('--out',type=Path,default=ROOT/'runs')
    parser.add_argument('--method',choices=['SpatialGlue','MultiGATE'])
    parser.add_argument('--dataset',help='Dataset ID in settings.csv')
    parser.add_argument('--backend',choices=['mclust','louvain','both'],default='both')
    parser.add_argument('--grid',action='store_true',help='Repeat the full reference-guided scale search')
    parser.add_argument('--save-labels',action='store_true')
    args=parser.parse_args()
    args.out.mkdir(parents=True,exist_ok=True)
    with (ROOT/'settings.csv').open() as f:
        jobs=[r for r in csv.DictReader(f) if (not args.dataset or args.dataset==r['id'])
              and (not args.method or args.method==r['method'])]
    if not jobs:
        parser.error('No matching method and dataset')
    rows=[]
    with threadpool_limits(limits=1):
        for row in jobs:
            rows.extend(compare(row,args))
    path=args.out/('grid.csv' if args.grid else 'selected.csv')
    with path.open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
if __name__=='__main__':
    main()
