from __future__ import annotations

import argparse
import gc
import json
import math
import subprocess
import sys
import tarfile
import time
from dataclasses import asdict, dataclass
from pathlib import Path
from typing import Any

import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc
import scipy.sparse as sp
import torch
import torch.nn as nn
import torch.nn.functional as F
from scipy.sparse.linalg import spsolve
from sklearn.decomposition import PCA
from sklearn.neighbors import NearestNeighbors
from sklearn.preprocessing import normalize


import os
BASE = Path(os.environ.get('TOPOLA_E4_ROOT', Path(__file__).resolve().parent)).resolve()
OUTPUT_ROOT = Path(__file__).resolve().parent / 'runs' / 'training'
SEED = 2026

@dataclass(frozen=True)
class TorchRunSpec:
    dataset_id: str
    adata1_path: str
    adata2_path: str
    input_kind: str
    modality_type: str
    hidden_dims: tuple[int, int]
    epochs: int
    lr: float
    temp: float
    protein_value: float
    spatial_model: str
    spatial_radius: float | None
    spatial_k: int
    max_features1: int | None
    max_features2: int | None
    relation_source: str
    label_source_path: str
    notes: str


def p(*parts: str) -> str:
    return str(BASE.joinpath(*parts))


TORCH_RUN_SPECS = {
    'spatialglue_human_lymph_node_A1': TorchRunSpec(
        dataset_id="spatialglue_human_lymph_node_A1",
        adata1_path=p("external/data/E4_spatial_rna_protein/GEO_GSE263617/GSM8195494_A1_LN.h5ad"),
        adata2_path=p("external/data/E4_spatial_rna_protein/GEO_GSE263617/GSM8195498_A1_LN_Protein.h5ad"),
        input_kind="paired_h5ad",
        modality_type="protein",
        hidden_dims=(512, 30),
        epochs=1000,
        lr=1e-4,
        temp=-12.0,
        protein_value=1.0,
        spatial_model="KNN",
        spatial_radius=None,
        spatial_k=6,
        max_features1=3000,
        max_features2=None,
        relation_source="gene_protein_name_match",
        label_source_path=p("external/data/E4_spatial_rna_protein/reference_benchmark/adata_all_human_lymph_node_A1.h5ad"),
        notes="RNA+protein paired h5ad from SpatialGlue A1; MultiGATE_torch is cross-method rerun.",
    ),
    'multigate_human_hippocampus': TorchRunSpec(
        dataset_id="multigate_human_hippocampus",
        adata1_path=p("external/repos/MultiGATE/Reproduce/clustering/human_hippData/human_hippResults/human_adata1.h5ad"),
        adata2_path=p("external/repos/MultiGATE/Reproduce/clustering/human_hippData/human_hippResults/human_adata2.h5ad"),
        input_kind="paired_h5ad",
        modality_type="ATAC_RNA",
        hidden_dims=(512, 30),
        epochs=1000,
        lr=1e-4,
        temp=1.0,
        protein_value=0.001,
        spatial_model="Radius",
        spatial_radius=100.0,
        spatial_k=6,
        max_features1=3000,
        max_features2=None,
        relation_source="existing_gene_peak_Net",
        label_source_path="same_as_adata1",
        notes="Official MultiGATE human hippocampus settings: ATAC_RNA, 1000 epochs.",
    ),
    'multigate_slidetags_melanoma': TorchRunSpec(
        dataset_id="multigate_slidetags_melanoma",
        adata1_path=p("external/repos/MultiGATE/Reproduce/clustering/slidetags_data/slidetags_Results/slidetags_adata1.h5ad"),
        adata2_path=p("external/repos/MultiGATE/Reproduce/clustering/slidetags_data/slidetags_Results/slidetags_adata2.h5ad"),
        input_kind="paired_h5ad",
        modality_type="ATAC",
        hidden_dims=(512, 30),
        epochs=3000,
        lr=1e-4,
        temp=1.0,
        protein_value=0.001,
        spatial_model="KNN",
        spatial_radius=None,
        spatial_k=6,
        max_features1=3000,
        max_features2=None,
        relation_source="existing_gene_peak_Net",
        label_source_path="same_as_adata1",
        notes="Official notebook uses bp_width=400 and 3000 epochs; existing gene_peak_Net is reused.",
    ),
    'multigate_spatial_rna_metabolomics': TorchRunSpec(
        dataset_id="multigate_spatial_rna_metabolomics",
        adata1_path=p("external/repos/MultiGATE/Reproduce/clustering/spatial_metabolic_RNA_data/outputSMST0209/STSM_MultiGATE.h5ad"),
        adata2_path=p("external/repos/MultiGATE/Reproduce/clustering/spatial_metabolic_RNA_data/InputData/SPM.h5ad"),
        input_kind="paired_h5ad",
        modality_type="protein",
        hidden_dims=(256, 10),
        epochs=3500,
        lr=1e-4,
        temp=-3.0,
        protein_value=0.01,
        spatial_model="Radius",
        spatial_radius=1000.0,
        spatial_k=6,
        max_features1=2000,
        max_features2=None,
        relation_source="existing_gene_peak_Net",
        label_source_path="same_as_adata1",
        notes="RNA+metabolomics uses the local processed STSM h5ad because it contains the prior-link graph.",
    ),
}
@dataclass
class PreparedGraph:
    row: torch.Tensor
    col: torch.Tensor
    weight: torch.Tensor
    n_nodes: int
    nnz: int

def write_json(path: Path, payload: Any) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(payload, ensure_ascii=False, indent=2, sort_keys=True) + "\n", encoding="utf-8")

def resolve_device(name: str) -> torch.device:
    if name == "auto":
        if torch.backends.mps.is_available():
            return torch.device("mps")
        return torch.device("cpu")
    return torch.device(name)

def set_all_seeds(seed: int) -> None:
    np.random.seed(seed)
    torch.manual_seed(seed)
    if torch.backends.mps.is_available():
        torch.mps.manual_seed(seed)

def dense_x(adata: ad.AnnData) -> np.ndarray:
    x = adata.X
    if sp.issparse(x):
        x = x.toarray()
    return np.asarray(x, dtype=np.float32)

def read_tissue_positions_from_tar(spatial_tar: Path) -> pd.DataFrame:
    with tarfile.open(spatial_tar, "r:gz") as handle:
        members = {
            Path(member.name).name: member
            for member in handle.getmembers()
            if Path(member.name).name in {"tissue_positions.csv", "tissue_positions_list.csv"}
        }
        if not members:
            raise FileNotFoundError(f"No tissue_positions.csv or tissue_positions_list.csv in {spatial_tar}")
        member = members.get("tissue_positions.csv") or members["tissue_positions_list.csv"]
        extracted = handle.extractfile(member)
        if extracted is None:
            raise FileNotFoundError(f"Could not extract {member.name} from {spatial_tar}")
        if Path(member.name).name == "tissue_positions.csv":
            pos = pd.read_csv(extracted)
        else:
            pos = pd.read_csv(extracted, header=None)
            pos.columns = [
                "barcode",
                "in_tissue",
                "array_row",
                "array_col",
                "pxl_row_in_fullres",
                "pxl_col_in_fullres",
            ]
    required = {"barcode", "pxl_row_in_fullres", "pxl_col_in_fullres"}
    missing = sorted(required - set(pos.columns))
    if missing:
        raise ValueError(f"{spatial_tar} tissue positions missing columns: {missing}")
    return pos.set_index("barcode")

def clr_normalize_each_cell(adata: ad.AnnData) -> ad.AnnData:
    out = adata.copy()
    x = dense_x(out)
    x = np.maximum(x, 0.0)
    log1p = np.log1p(x)
    out.X = (log1p - np.mean(log1p, axis=1, keepdims=True)).astype(np.float32)
    return out

def set_hvg(adata: ad.AnnData, n_top: int, seed: int) -> dict[str, Any]:
    if "highly_variable" in adata.var and int(np.asarray(adata.var["highly_variable"]).sum()) > 1:
        mask = np.asarray(adata.var["highly_variable"], dtype=bool)
        if mask.sum() > n_top:
            ranking_cols = ["highly_variable_rank", "variances_norm", "means"]
            selected = pd.Series(False, index=adata.var_names)
            for col in ranking_cols:
                if col in adata.var:
                    rank = pd.to_numeric(adata.var[col], errors="coerce")
                    chosen = rank.sort_values(ascending=True, na_position="last").index[:n_top]
                    selected.loc[chosen] = True
                    break
            if not selected.any():
                selected.iloc[:n_top] = True
            adata.var["highly_variable"] = selected.to_numpy(dtype=bool)
        return {"hvg_source": "existing", "hvg_count": int(np.asarray(adata.var["highly_variable"]).sum())}
    n_top = min(n_top, adata.n_vars)
    try:
        counts = adata.copy()
        sc.pp.highly_variable_genes(counts, n_top_genes=n_top, flavor="seurat_v3")
        adata.var["highly_variable"] = counts.var["highly_variable"].to_numpy(dtype=bool)
        return {"hvg_source": "seurat_v3", "hvg_count": int(adata.var["highly_variable"].sum())}
    except Exception as exc:
        fallback = adata.copy()
        sc.pp.normalize_total(fallback, target_sum=1e4)
        sc.pp.log1p(fallback)
        sc.pp.highly_variable_genes(fallback, n_top_genes=n_top, flavor="cell_ranger")
        adata.var["highly_variable"] = fallback.var["highly_variable"].to_numpy(dtype=bool)
        return {
            "hvg_source": "cell_ranger_log_fallback",
            "hvg_count": int(adata.var["highly_variable"].sum()),
            "hvg_error": f"{type(exc).__name__}: {exc}",
            "seed": int(seed),
        }

def pca_if_needed(adata: ad.AnnData, n_components: int, seed: int) -> np.ndarray:
    if "feat" in adata.obsm and adata.obsm["feat"].shape[1] >= 2:
        return np.asarray(adata.obsm["feat"], dtype=np.float32)
    x = dense_x(adata)
    n_components = min(n_components, max(2, adata.n_obs - 1), max(2, adata.n_vars - 1))
    return PCA(n_components=n_components, random_state=seed).fit_transform(x).astype(np.float32)

def preprocess_matrix_h5_pair(spec: TorchRunSpec) -> tuple[ad.AnnData, ad.AnnData, dict[str, Any]]:
    raw = sc.read_10x_h5(spec.adata1_path, gex_only=False)
    raw.var_names_make_unique()
    if "feature_types" not in raw.var:
        raise ValueError(f"{spec.dataset_id}: 10x h5 missing var['feature_types']")
    gex = raw[:, raw.var["feature_types"] == "Gene Expression"].copy()
    adt = raw[:, raw.var["feature_types"] == "Antibody Capture"].copy()
    if gex.n_vars == 0 or adt.n_vars == 0:
        raise ValueError(f"{spec.dataset_id}: expected Gene Expression and Antibody Capture features")
    sc.pp.filter_genes(gex, min_cells=3)
    hvg_diag = set_hvg(gex, spec.max_features1 or 3000, SEED)
    sc.pp.normalize_total(gex, target_sum=1e4)
    sc.pp.log1p(gex)
    gex = gex[:, np.asarray(gex.var["highly_variable"], dtype=bool)].copy()
    adt = clr_normalize_each_cell(adt)
    pos = read_tissue_positions_from_tar(Path(spec.adata2_path))
    common = pd.Index(gex.obs_names.astype(str)).intersection(pd.Index(pos.index.astype(str)))
    if len(common) == 0:
        raise ValueError(f"{spec.dataset_id}: no overlap between 10x matrix barcodes and tissue positions")
    gex = gex[common].copy()
    adt = adt[common].copy()
    spatial = pos.loc[common, ["pxl_col_in_fullres", "pxl_row_in_fullres"]].to_numpy(dtype=np.float32)
    gex.obsm["spatial"] = spatial
    adt.obsm["spatial"] = spatial.copy()
    return gex, adt, {
        "loader": "10x_h5_spatial",
        "feature_type_counts": raw.var["feature_types"].astype(str).value_counts().to_dict(),
        "spatial_overlap_n": int(len(common)),
        "hvg_diag": hvg_diag,
    }

def preprocess_paired_h5ad(spec: TorchRunSpec) -> tuple[ad.AnnData, ad.AnnData, dict[str, Any]]:
    adata1 = sc.read_h5ad(spec.adata1_path)
    adata2 = sc.read_h5ad(spec.adata2_path)
    adata1.var_names_make_unique()
    adata2.var_names_make_unique()
    ids1 = pd.Index(adata1.obs_names.astype(str))
    ids2 = pd.Index(adata2.obs_names.astype(str))
    common = ids1.intersection(ids2)
    if len(common) == 0:
        if adata1.n_obs == adata2.n_obs:
            common = ids1
            adata2.obs_names = adata1.obs_names.copy()
        else:
            raise ValueError(f"{spec.dataset_id}: no barcode overlap and n_obs differs")
    adata1 = adata1[common].copy()
    adata2 = adata2[common].copy()
    if "spatial" not in adata1.obsm and "spatial" in adata2.obsm:
        adata1.obsm["spatial"] = np.asarray(adata2.obsm["spatial"], dtype=np.float32)
    if "spatial" not in adata2.obsm and "spatial" in adata1.obsm:
        adata2.obsm["spatial"] = np.asarray(adata1.obsm["spatial"], dtype=np.float32)
    if "spatial" not in adata1.obsm:
        raise ValueError(f"{spec.dataset_id}: missing spatial coordinates")
    if spec.modality_type == "protein":
        adata2 = clr_normalize_each_cell(adata2)
    if spec.max_features1:
        if "highly_variable" not in adata1.var or int(np.asarray(adata1.var.get("highly_variable", [])).sum()) <= 1:
            set_hvg(adata1, spec.max_features1, SEED)
        if "highly_variable" in adata1.var:
            mask = np.asarray(adata1.var["highly_variable"], dtype=bool)
            if mask.sum() > 1:
                adata1 = adata1[:, mask].copy()
    if spec.max_features2 and adata2.n_vars > spec.max_features2:
        if "highly_variable" in adata2.var and int(np.asarray(adata2.var["highly_variable"]).sum()) > 1:
            adata2 = adata2[:, np.asarray(adata2.var["highly_variable"], dtype=bool)].copy()
        else:
            adata2 = adata2[:, : spec.max_features2].copy()
    return adata1, adata2, {
        "loader": "paired_h5ad",
        "overlap_n": int(len(common)),
        "overlap_ratio_adata1": float(len(common) / max(1, len(ids1))),
        "overlap_ratio_adata2": float(len(common) / max(1, len(ids2))),
    }

def build_spatial_net_from_coords(
    adata: ad.AnnData,
    *,
    model: str,
    radius: float | None,
    k: int,
) -> pd.DataFrame:
    coords = np.asarray(adata.obsm["spatial"], dtype=np.float64)
    if model == "Radius" and radius is not None:
        nbrs = NearestNeighbors(radius=radius).fit(coords)
        distances, indices = nbrs.radius_neighbors(coords, return_distance=True)
        rows = []
        for i, idx in enumerate(indices):
            dist = distances[i]
            for j, d in zip(idx, dist):
                if d > 0:
                    rows.append((adata.obs_names[i], adata.obs_names[j], float(d)))
        if rows:
            return pd.DataFrame(rows, columns=["Cell1", "Cell2", "Distance"])
    nbrs = NearestNeighbors(n_neighbors=min(k + 1, adata.n_obs)).fit(coords)
    distances, indices = nbrs.kneighbors(coords)
    rows = []
    for i in range(indices.shape[0]):
        for j, d in zip(indices[i], distances[i]):
            if d > 0:
                rows.append((adata.obs_names[i], adata.obs_names[j], float(d)))
    return pd.DataFrame(rows, columns=["Cell1", "Cell2", "Distance"])

def spatial_net_to_adj(adata: ad.AnnData, spec: TorchRunSpec) -> tuple[sp.coo_matrix, dict[str, Any]]:
    net = None
    if "Spatial_Net" in adata.uns:
        try:
            candidate = pd.DataFrame(adata.uns["Spatial_Net"]).copy()
            if {"Cell1", "Cell2"}.issubset(candidate.columns):
                net = candidate
        except Exception:
            net = None
    source = "existing_Spatial_Net"
    if net is None or net.empty:
        net = build_spatial_net_from_coords(
            adata,
            model=spec.spatial_model,
            radius=spec.spatial_radius,
            k=spec.spatial_k,
        )
        source = f"rebuilt_{spec.spatial_model}"
    cell_to_i = dict(zip(map(str, adata.obs_names), range(adata.n_obs)))
    c1 = net["Cell1"].astype(str).map(cell_to_i)
    c2 = net["Cell2"].astype(str).map(cell_to_i)
    valid = c1.notna() & c2.notna()
    row = c1[valid].astype(int).to_numpy()
    col = c2[valid].astype(int).to_numpy()
    adj = sp.coo_matrix((np.ones(len(row), dtype=np.float32), (row, col)), shape=(adata.n_obs, adata.n_obs))
    return adj, {
        "spatial_graph_source": source,
        "spatial_edges": int(adj.nnz),
        "spatial_neighbors_per_cell": float(adj.nnz / max(1, adata.n_obs)),
    }

def clean_feature_name(value: Any) -> str:
    text = str(value).strip().upper()
    for token in ("ANTI-", "ANTIHUMAN", "HUMAN", "MOUSE", "RAT", "TOTAL"):
        text = text.replace(token, "")
    return "".join(ch for ch in text if ch.isalnum())

def build_gene_protein_net(adata1: ad.AnnData, adata2: ad.AnnData) -> pd.DataFrame:
    gene_by_clean: dict[str, str] = {}
    for name in map(str, adata1.var_names):
        cleaned = clean_feature_name(name)
        gene_by_clean.setdefault(cleaned, name)
    rows = []
    for protein in map(str, adata2.var_names):
        candidates = [protein]
        if "gene_ids" in adata2.var.columns:
            candidates.append(str(adata2.var.loc[protein, "gene_ids"]))
        if "secondary_name" in adata2.var.columns:
            candidates.append(str(adata2.var.loc[protein, "secondary_name"]))
        for candidate in candidates:
            cleaned = clean_feature_name(candidate)
            if cleaned in gene_by_clean:
                rows.append((gene_by_clean[cleaned], protein))
                break
    return pd.DataFrame(rows, columns=["Gene", "Peak"])

def feature_lookup(adata_obj: ad.AnnData, extra_cols: tuple[str, ...] = ()) -> dict[str, int]:
    lookup: dict[str, int] = {}
    for idx, name in enumerate(map(str, adata_obj.var_names)):
        for key in {name, name.upper(), clean_feature_name(name)}:
            lookup.setdefault(key, idx)
    for col in extra_cols:
        if col not in adata_obj.var.columns:
            continue
        for idx, value in enumerate(map(str, adata_obj.var[col].to_numpy())):
            for key in {value, value.upper(), clean_feature_name(value)}:
                lookup.setdefault(key, idx)
    return lookup

def map_feature_series(values: pd.Series, lookup: dict[str, int]) -> pd.Series:
    def resolve(value: Any) -> int | float:
        text = str(value)
        for key in (text, text.upper(), clean_feature_name(text)):
            if key in lookup:
                return lookup[key]
        return np.nan

    return values.map(resolve)

def relation_net_to_adj(adata1: ad.AnnData, adata2: ad.AnnData, spec: TorchRunSpec) -> tuple[sp.coo_matrix, dict[str, Any]]:
    net = None
    source = "none"
    for obj in (adata1, adata2):
        if "gene_peak_Net" in obj.uns:
            try:
                candidate = pd.DataFrame(obj.uns["gene_peak_Net"]).copy()
                if {"Gene", "Peak"}.issubset(candidate.columns):
                    net = candidate
                    source = "existing_gene_peak_Net"
                    break
            except Exception:
                pass
    if net is None or net.empty:
        net = build_gene_protein_net(adata1, adata2)
        source = "rebuilt_gene_protein_name_match"
    if net.empty:
        raise ValueError(f"{spec.dataset_id}: feature relation graph is empty")
    genes = feature_lookup(adata1, extra_cols=("gene_name", "gene_ids"))
    peaks = feature_lookup(adata2, extra_cols=("mz", "gene_ids", "secondary_name"))
    g = map_feature_series(net["Gene"].astype(str), genes)
    q = map_feature_series(net["Peak"].astype(str), peaks)
    valid = g.notna() & q.notna()
    if int(valid.sum()) == 0:
        raise ValueError(f"{spec.dataset_id}: feature relation graph has no valid edges after feature filtering")
    row_gene = g[valid].astype(int).to_numpy()
    col_peak = q[valid].astype(int).to_numpy() + adata1.n_vars
    if spec.modality_type in {"ATAC", "ATAC_RNA"} and "Distance" in net.columns:
        dist = pd.to_numeric(net.loc[valid, "Distance"], errors="coerce").fillna(0).to_numpy(dtype=np.float32)
        width = 2000.0 if spec.modality_type == "ATAC_RNA" else 400.0
        weights = ((dist + width) / width) ** (-0.75)
    else:
        weights = np.ones(row_gene.shape[0], dtype=np.float32) * float(spec.protein_value)
    rows = np.concatenate([row_gene, col_peak])
    cols = np.concatenate([col_peak, row_gene])
    vals = np.concatenate([weights, weights]).astype(np.float32)
    adj = sp.coo_matrix((vals, (rows, cols)), shape=(adata1.n_vars + adata2.n_vars, adata1.n_vars + adata2.n_vars))
    return adj, {
        "relation_graph_source": source,
        "relation_edges_directed": int(adj.nnz),
        "relation_edges_pairs_valid": int(valid.sum()),
        "relation_weight_min": float(vals.min()) if vals.size else math.nan,
        "relation_weight_max": float(vals.max()) if vals.size else math.nan,
    }

def prepare_graph(adj: sp.spmatrix, device: torch.device) -> PreparedGraph:
    adj = adj + sp.eye(adj.shape[0], format="coo", dtype=np.float32)
    adj = adj.tocoo().astype(np.float32)
    row = torch.as_tensor(adj.col, dtype=torch.long, device=device)
    col = torch.as_tensor(adj.row, dtype=torch.long, device=device)
    weight = torch.as_tensor(adj.data, dtype=torch.float32, device=device).clamp_min(1e-12)
    return PreparedGraph(row=row, col=col, weight=weight, n_nodes=int(adj.shape[0]), nnz=int(adj.nnz))

def sparse_row_softmax(graph: PreparedGraph, logits: torch.Tensor) -> torch.Tensor:
    row = graph.row
    max_per_row = torch.full((graph.n_nodes,), -torch.inf, dtype=logits.dtype, device=logits.device)
    max_per_row.scatter_reduce_(0, row, logits, reduce="amax", include_self=True)
    exps = torch.exp(logits - max_per_row[row])
    denom = torch.zeros((graph.n_nodes,), dtype=logits.dtype, device=logits.device)
    denom.index_add_(0, row, exps)
    return exps / denom[row].clamp_min(1e-12)

def graph_attention_values(graph: PreparedGraph, x: torch.Tensor, v0: torch.Tensor, v1: torch.Tensor) -> torch.Tensor:
    f0 = x.matmul(v0).squeeze(1)
    f1 = x.matmul(v1).squeeze(1)
    logits = f0[graph.row] + f1[graph.col]
    unnormalized = torch.log(graph.weight).to(logits.dtype) * torch.sigmoid(logits)
    return sparse_row_softmax(graph, unnormalized)

def graph_spmm(graph: PreparedGraph, values: torch.Tensor, x: torch.Tensor) -> torch.Tensor:
    out = torch.zeros((graph.n_nodes, x.shape[1]), dtype=x.dtype, device=x.device)
    out.index_add_(0, graph.row, values[:, None] * x[graph.col])
    return out

class MultiGATETorch(nn.Module):
    def __init__(
        self,
        input_dim1: int,
        input_dim2: int,
        hidden_dims: tuple[int, int],
        spot_num: int,
        *,
        temp: float,
        nonlinear: bool = True,
        weight_decay: float = 1e-4,
    ) -> None:
        super().__init__()
        dims1 = (input_dim1, *hidden_dims)
        dims2 = (input_dim2, *hidden_dims)
        self.n_layers = len(dims1) - 1
        self.nonlinear = nonlinear
        self.weight_decay = float(weight_decay)
        self.w1 = nn.ParameterList([nn.Parameter(torch.empty(dims1[i], dims1[i + 1])) for i in range(self.n_layers)])
        self.w2 = nn.ParameterList([nn.Parameter(torch.empty(dims2[i], dims2[i + 1])) for i in range(self.n_layers)])
        self.v1_0 = nn.ParameterList([nn.Parameter(torch.empty(dims1[i + 1], 1)) for i in range(self.n_layers - 1)])
        self.v1_1 = nn.ParameterList([nn.Parameter(torch.empty(dims1[i + 1], 1)) for i in range(self.n_layers - 1)])
        self.v2_0 = nn.ParameterList([nn.Parameter(torch.empty(dims2[i + 1], 1)) for i in range(self.n_layers - 1)])
        self.v2_1 = nn.ParameterList([nn.Parameter(torch.empty(dims2[i + 1], 1)) for i in range(self.n_layers - 1)])
        self.vgp_0 = nn.Parameter(torch.empty(spot_num, 1))
        self.vgp_1 = nn.Parameter(torch.empty(spot_num, 1))
        latent_dim = hidden_dims[-1]
        self.proj1 = nn.Parameter(torch.empty(latent_dim, latent_dim))
        self.proj2 = nn.Parameter(torch.empty(latent_dim, latent_dim))
        self.temperature = nn.Parameter(torch.tensor(float(temp), dtype=torch.float32))
        self.reset_parameters()

    def reset_parameters(self) -> None:
        for param in list(self.w1) + list(self.w2) + list(self.v1_0) + list(self.v1_1) + list(self.v2_0) + list(self.v2_1):
            nn.init.xavier_uniform_(param)
        nn.init.xavier_uniform_(self.vgp_0)
        nn.init.xavier_uniform_(self.vgp_1)
        nn.init.normal_(self.proj1)
        nn.init.normal_(self.proj2)

    def l2_penalty(self) -> torch.Tensor:
        loss = torch.zeros((), dtype=self.proj1.dtype, device=self.proj1.device)
        for param in list(self.w1) + list(self.w2) + [self.proj1, self.proj2]:
            loss = loss + 0.5 * torch.sum(param * param)
        return loss * self.weight_decay

    def forward(self, spatial: PreparedGraph, relation: PreparedGraph, x1: torch.Tensor, x2: torch.Tensor) -> dict[str, torch.Tensor]:
        h = torch.cat([x1.T, x2.T], dim=0)
        att_gp = graph_attention_values(relation, h, self.vgp_0, self.vgp_1)
        h = F.relu(graph_spmm(relation, att_gp, h))
        h1 = h[: x1.shape[1], :].T
        h2 = h[x1.shape[1] :, :].T
        att1: dict[int, torch.Tensor] = {}
        att2: dict[int, torch.Tensor] = {}
        for layer in range(self.n_layers):
            h1 = h1.matmul(self.w1[layer])
            h2 = h2.matmul(self.w2[layer])
            if layer != self.n_layers - 1:
                att1[layer] = graph_attention_values(spatial, h1, self.v1_0[layer], self.v1_1[layer])
                att2[layer] = graph_attention_values(spatial, h2, self.v2_0[layer], self.v2_1[layer])
                h1 = graph_spmm(spatial, att1[layer], h1)
                h2 = graph_spmm(spatial, att2[layer], h2)
                if self.nonlinear:
                    h1 = F.elu(h1)
                    h2 = F.elu(h2)
        z1 = h1
        z2 = h2
        rec1 = z1
        rec2 = z2
        for layer in range(self.n_layers - 1, -1, -1):
            rec1 = rec1.matmul(self.w1[layer].T)
            rec2 = rec2.matmul(self.w2[layer].T)
            if layer != 0:
                rec1 = graph_spmm(spatial, att1[layer - 1], rec1)
                rec2 = graph_spmm(spatial, att2[layer - 1], rec2)
                if self.nonlinear:
                    rec1 = F.elu(rec1)
                    rec2 = F.elu(rec2)
        h_rec = torch.cat([rec1.T, rec2.T], dim=0)
        h_rec = F.elu(graph_spmm(relation, att_gp, h_rec))
        rec1 = h_rec[: x1.shape[1], :].T
        rec2 = h_rec[x1.shape[1] :, :].T
        emb1 = F.normalize(z1.matmul(self.proj1), dim=1)
        emb2 = F.normalize(z2.matmul(self.proj2), dim=1)
        logits = emb1.matmul(emb2.T) * torch.exp(self.temperature).clamp(max=1e6)
        labels = torch.arange(logits.shape[0], device=logits.device)
        clip_loss = 0.5 * (F.cross_entropy(logits, labels) + F.cross_entropy(logits.T, labels))
        loss1 = torch.sqrt(torch.sum((x1 - rec1) ** 2).clamp_min(1e-12))
        loss2 = torch.sqrt(torch.sum((x2 - rec2) ** 2).clamp_min(1e-12))
        weight_loss = self.l2_penalty()
        loss = loss1 + loss2 + weight_loss + clip_loss
        return {
            "loss": loss,
            "loss_rna": loss1,
            "loss_mod2": loss2,
            "loss_clip": clip_loss,
            "loss_weight_decay": weight_loss,
            "emb1": emb1,
            "emb2": emb2,
            "rec1": rec1,
            "rec2": rec2,
        }

def load_and_prepare_pair(spec: TorchRunSpec) -> tuple[ad.AnnData, ad.AnnData, dict[str, Any]]:
    if spec.input_kind == "10x_h5_spatial":
        return preprocess_matrix_h5_pair(spec)
    if spec.input_kind == "paired_h5ad":
        return preprocess_paired_h5ad(spec)
    raise ValueError(f"Unsupported input_kind={spec.input_kind}")

def train_multigate_torch(
    spec: TorchRunSpec,
    *,
    device: torch.device,
    epochs_override: int | None,
    force: bool,
) -> tuple[Path | None, dict[str, Any]]:
    dataset_dir = OUTPUT_ROOT / "datasets" / "MultiGATE_torch" / spec.dataset_id
    dataset_dir.mkdir(parents=True, exist_ok=True)
    out_path = dataset_dir / "multigate_torch_adata1.h5ad"
    manifest_path = dataset_dir / "training_manifest.json"
    if out_path.exists() and manifest_path.exists() and not force:
        return out_path, json.loads(manifest_path.read_text(encoding="utf-8"))

    started = time.perf_counter()
    manifest: dict[str, Any] = {
        **asdict(spec),
        "training_status": "not_started",
        "training_error": "",
        "device": str(device),
        "seed": SEED,
    }
    try:
        set_all_seeds(SEED)
        adata1, adata2, loader_diag = load_and_prepare_pair(spec)
        spatial_adj, spatial_diag = spatial_net_to_adj(adata1, spec)
        relation_adj, relation_diag = relation_net_to_adj(adata1, adata2, spec)
        x1_np = dense_x(adata1)
        x2_np = dense_x(adata2)
        x1_np = np.nan_to_num(x1_np, nan=0.0, posinf=0.0, neginf=0.0).astype(np.float32)
        x2_np = np.nan_to_num(x2_np, nan=0.0, posinf=0.0, neginf=0.0).astype(np.float32)
        x1 = torch.as_tensor(x1_np, dtype=torch.float32, device=device)
        x2 = torch.as_tensor(x2_np, dtype=torch.float32, device=device)
        spatial = prepare_graph(spatial_adj, device)
        relation = prepare_graph(relation_adj, device)
        model = MultiGATETorch(
            input_dim1=x1.shape[1],
            input_dim2=x2.shape[1],
            hidden_dims=spec.hidden_dims,
            spot_num=x1.shape[0],
            temp=spec.temp,
            weight_decay=1e-4,
        ).to(device)
        optimizer = torch.optim.Adam(model.parameters(), lr=spec.lr)
        epochs = int(epochs_override or spec.epochs)
        losses: list[dict[str, float]] = []
        for epoch in range(epochs):
            optimizer.zero_grad(set_to_none=True)
            out = model(spatial, relation, x1, x2)
            out["loss"].backward()
            torch.nn.utils.clip_grad_norm_(model.parameters(), max_norm=5.0)
            optimizer.step()
            if epoch == 0 or epoch == epochs - 1 or (epoch + 1) % max(1, min(100, epochs // 10 or 1)) == 0:
                loss_row = {
                    "epoch": int(epoch + 1),
                    "loss": float(out["loss"].detach().cpu()),
                    "loss_rna": float(out["loss_rna"].detach().cpu()),
                    "loss_mod2": float(out["loss_mod2"].detach().cpu()),
                    "loss_clip": float(out["loss_clip"].detach().cpu()),
                    "temperature": float(model.temperature.detach().cpu()),
                }
                losses.append(loss_row)
                print(
                    f"[train] {spec.dataset_id} epoch {epoch + 1}/{epochs} "
                    f"loss={loss_row['loss']:.4f} clip={loss_row['loss_clip']:.4f}",
                    flush=True,
                )
        with torch.no_grad():
            out = model(spatial, relation, x1, x2)
            emb1 = out["emb1"].detach().cpu().numpy()
            emb2 = out["emb2"].detach().cpu().numpy()
        clip_all = (normalize(emb1, norm="l2") + normalize(emb2, norm="l2")) / 2.0
        adata1.obsm["MultiGATE_torch"] = emb1.astype(np.float32)
        adata1.obsm["MultiGATE_torch_mod2"] = emb2.astype(np.float32)
        adata1.obsm["MultiGATE_torch_clip_all"] = clip_all.astype(np.float32)
        if spec.label_source_path and spec.label_source_path not in {"same_as_adata1"}:
            ref = sc.read_h5ad(spec.label_source_path)
            overlap = pd.Index(adata1.obs_names.astype(str)).intersection(pd.Index(ref.obs_names.astype(str)))
            for col in ref.obs.columns:
                if col not in adata1.obs and len(overlap) > 0:
                    values = pd.Series(index=adata1.obs_names, dtype=object)
                    values.loc[overlap] = ref.obs.loc[overlap, col].astype(str).to_numpy()
                    adata1.obs[col] = values
        adata1.uns["MultiGATE_torch_training_loss"] = pd.DataFrame(losses)
        manifest.update(
            {
                "training_status": "completed",
                "runtime_sec": float(time.perf_counter() - started),
                "epochs_ran": int(epochs),
                "n_obs": int(adata1.n_obs),
                "n_vars1": int(adata1.n_vars),
                "n_vars2": int(adata2.n_vars),
                "embedding_key": "MultiGATE_torch_clip_all",
                "output_h5ad": str(out_path),
                **{f"loader_{k}": v for k, v in loader_diag.items()},
                **spatial_diag,
                **relation_diag,
                "loss_trace": losses,
            }
        )
        adata1.write_h5ad(out_path)
        write_json(manifest_path, manifest)
        del model, x1, x2, out, adata2
        gc.collect()
        return out_path, manifest
    except Exception as exc:
        manifest.update(
            {
                "training_status": "blocked",
                "training_error": f"{type(exc).__name__}: {exc}",
                "runtime_sec": float(time.perf_counter() - started),
            }
        )
        write_json(manifest_path, manifest)
        return None, manifest

def safe_id(value: Any) -> str:
    return str(value).replace(".", "p").replace("-", "m").replace("/", "_")
