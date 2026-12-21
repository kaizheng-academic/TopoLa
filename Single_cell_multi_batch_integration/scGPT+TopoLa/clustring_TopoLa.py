"""Cluster the tutorial graph with the original Louvain backend defaults."""
import scanpy as sc
import Louvain_TopoLa


def cluster_once(adata, *, cluster_key, use_rep, TopoLa_bool, TopoLa_alpha):
    if 'neighbors' not in adata.uns:
        sc.pp.neighbors(adata, use_rep=use_rep)
    Louvain_TopoLa.louvain(adata, resolution=None, key_added=cluster_key,
                           TopoLa_bool=TopoLa_bool, TopoLa_alpha=TopoLa_alpha)
