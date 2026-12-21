from __future__ import annotations

import argparse
import gc
import json
import math
import subprocess
import sys
import time
from dataclasses import asdict
from pathlib import Path
from typing import Any

import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc
import scipy.sparse as sp
import torch
from sklearn.decomposition import PCA, TruncatedSVD


import os
BASE = Path(os.environ.get('TOPOLA_E4_ROOT', Path(__file__).resolve().parent)).resolve()
OUTPUT_ROOT = Path(__file__).resolve().parent / 'runs' / 'training'
SEED = 2026
sys.path.insert(0, str(BASE/'external'/'repos'/'SpatialGlue'))
from SpatialGlue.SpatialGlue_pyG import Train_SpatialGlue
from SpatialGlue.preprocess import construct_neighbor_graph
from multigate import TorchRunSpec, load_and_prepare_pair, set_all_seeds, write_json
def resolve_device(name: str) -> torch.device:
    if name == "auto":
        # SpatialGlue uses torch sparse operations; CPU is the stable backend on this MPS machine.
        return torch.device("cpu")
    return torch.device(name)


def safe_id(value: Any) -> str:
    return str(value).replace(".", "p").replace("-", "m").replace("/", "_")


def dense_x(adata_obj: ad.AnnData) -> np.ndarray:
    x = adata_obj.X
    if sp.issparse(x):
        x = x.toarray()
    return np.asarray(x, dtype=np.float32)


def spatialglue_datatype(spec: TorchRunSpec) -> tuple[str, str]:
    # Use the recorded datatype and preprocessing mode for each of the four datasets.
    modes = {
        'spatialglue_human_lymph_node_A1': ('10x', 'official_10x'),
        'multigate_human_hippocampus': ('Spatial-epigenome-transcriptome', 'official_or_simulation_spatial_epigenome_adapter'),
        'multigate_slidetags_melanoma': ('Spatial-epigenome-transcriptome', 'off_label_adapter_slidetags'),
        'multigate_spatial_rna_metabolomics': ('SPOTS', 'off_label_adapter_rna_metabolomics'),
    }
    return modes[spec.dataset_id]



def feature_embedding(adata_obj: ad.AnnData, *, n_components: int, seed: int, prefer_lsi: bool) -> np.ndarray:
    if "feat" in adata_obj.obsm and adata_obj.obsm["feat"].shape[1] >= 2:
        feat = np.asarray(adata_obj.obsm["feat"], dtype=np.float32)
    elif prefer_lsi and "X_lsi" in adata_obj.obsm and adata_obj.obsm["X_lsi"].shape[1] >= 2:
        feat = np.asarray(adata_obj.obsm["X_lsi"], dtype=np.float32)
    else:
        n_components = min(n_components, max(2, adata_obj.n_obs - 1), max(2, adata_obj.n_vars - 1))
        if sp.issparse(adata_obj.X):
            feat = TruncatedSVD(n_components=n_components, random_state=seed).fit_transform(adata_obj.X).astype(np.float32)
        else:
            feat = PCA(n_components=n_components, random_state=seed).fit_transform(dense_x(adata_obj)).astype(np.float32)
    feat = np.nan_to_num(feat, nan=0.0, posinf=0.0, neginf=0.0).astype(np.float32)
    col_std = feat.std(axis=0, keepdims=True)
    feat = (feat - feat.mean(axis=0, keepdims=True)) / np.where(col_std > 1e-8, col_std, 1.0)
    return feat.astype(np.float32)


def add_spatialglue_features(adata1: ad.AnnData, adata2: ad.AnnData, spec: TorchRunSpec) -> dict[str, Any]:
    prefer_lsi = spec.modality_type in {"ATAC", "ATAC_RNA"}
    adata1.obsm["feat"] = feature_embedding(adata1, n_components=50, seed=SEED, prefer_lsi=False)
    n2 = 20 if spec.modality_type == "protein" or adata2.n_vars <= 100 else 50
    adata2.obsm["feat"] = feature_embedding(adata2, n_components=n2, seed=SEED, prefer_lsi=prefer_lsi)
    return {
        "feat1_shape": list(adata1.obsm["feat"].shape),
        "feat2_shape": list(adata2.obsm["feat"].shape),
        "feat2_prefer_lsi": bool(prefer_lsi),
    }


def copy_reference_obs(adata_obj: ad.AnnData, spec: TorchRunSpec) -> dict[str, Any]:
    if not spec.label_source_path or spec.label_source_path == "same_as_adata1":
        return {"reference_obs_copied": False, "reference_overlap": None}
    ref_path = Path(spec.label_source_path)
    if not ref_path.exists():
        return {"reference_obs_copied": False, "reference_overlap": 0, "reference_warning": "missing_reference_h5ad"}
    ref = sc.read_h5ad(ref_path)
    overlap = pd.Index(adata_obj.obs_names.astype(str)).intersection(pd.Index(ref.obs_names.astype(str)))
    for col in ref.obs.columns:
        if col not in adata_obj.obs and len(overlap) > 0:
            values = pd.Series(index=adata_obj.obs_names, dtype=object)
            values.loc[overlap] = ref.obs.loc[overlap, col].astype(str).to_numpy()
            adata_obj.obs[col] = values
    return {"reference_obs_copied": True, "reference_overlap": int(len(overlap))}


def train_spatialglue(
    spec: TorchRunSpec,
    *,
    device: torch.device,
    epochs_override: int | None,
    force: bool,
) -> tuple[Path | None, dict[str, Any]]:
    dataset_dir = OUTPUT_ROOT / "datasets" / "SpatialGlue" / spec.dataset_id
    dataset_dir.mkdir(parents=True, exist_ok=True)
    out_path = dataset_dir / "spatialglue_adata1.h5ad"
    manifest_path = dataset_dir / "training_manifest.json"
    if out_path.exists() and manifest_path.exists() and not force:
        return out_path, json.loads(manifest_path.read_text(encoding="utf-8"))
    started = time.perf_counter()
    datatype, adapter_status = spatialglue_datatype(spec)
    manifest: dict[str, Any] = {
        **asdict(spec),
        "method": "SpatialGlue",
        "training_status": "not_started",
        "training_error": "",
        "device": str(device),
        "seed": SEED,
        "spatialglue_datatype": datatype,
        "spatialglue_adapter_status": adapter_status,
    }
    try:
        set_all_seeds(SEED)
        adata1, adata2, loader_diag = load_and_prepare_pair(spec)
        feat_diag = add_spatialglue_features(adata1, adata2, spec)
        data = construct_neighbor_graph(adata1, adata2, datatype=datatype)
        trainer = Train_SpatialGlue(
            data,
            datatype=datatype,
            device=device,
            random_seed=SEED,
            learning_rate=1e-4,
            weight_decay=0.0,
        )
        if epochs_override is not None:
            trainer.epochs = int(epochs_override)
        print(
            f"[train] {spec.dataset_id} SpatialGlue datatype={datatype} "
            f"adapter={adapter_status} epochs={trainer.epochs}",
            flush=True,
        )
        output = trainer.train()
        adata1.obsm["SpatialGlue"] = np.asarray(output["SpatialGlue"], dtype=np.float32)
        adata1.obsm["SpatialGlue_omics1"] = np.asarray(output["emb_latent_omics1"], dtype=np.float32)
        adata1.obsm["SpatialGlue_omics2"] = np.asarray(output["emb_latent_omics2"], dtype=np.float32)
        adata1.obsm["emb_combined"] = adata1.obsm["SpatialGlue"]
        ref_diag = copy_reference_obs(adata1, spec)
        manifest.update(
            {
                "training_status": "completed",
                "runtime_sec": float(time.perf_counter() - started),
                "epochs_ran": int(trainer.epochs),
                "n_obs": int(adata1.n_obs),
                "n_vars1": int(adata1.n_vars),
                "n_vars2": int(adata2.n_vars),
                "embedding_key": "SpatialGlue",
                "output_h5ad": str(out_path),
                **{f"loader_{k}": v for k, v in loader_diag.items()},
                **feat_diag,
                **ref_diag,
            }
        )
        adata1.write_h5ad(out_path)
        write_json(manifest_path, manifest)
        del trainer, adata2, data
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
