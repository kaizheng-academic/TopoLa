"""Train a GraphST representation for one DLPFC section."""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd
import scanpy as sc
import torch
from sklearn.decomposition import PCA
from GraphST import GraphST

def main():
    p = argparse.ArgumentParser()
    p.add_argument('section')
    p.add_argument('--seed',type=int,default=41)
    p.add_argument('--device',default='cpu')
    args=p.parse_args()
    folder=Path('data')/args.section
    adata=sc.read_visium(folder,count_file='filtered_feature_bc_matrix.h5',load_images=True)
    adata.var_names_make_unique()
    obj=GraphST.GraphST(adata,device=torch.device(args.device),random_seed=args.seed).train()
    meta=pd.read_csv(folder/'metadata.tsv',sep='\t',index_col=0,low_memory=False)
    mask=meta.loc[obj.obs_names,'layer_guess'].notna().to_numpy()
    X=PCA(n_components=20,random_state=42).fit_transform(np.asarray(obj.obsm['emb'][mask],dtype=np.float64))
    out=Path('runs')
    out.mkdir(exist_ok=True)
    np.savez_compressed(out/f'{args.section}_{args.seed}.npz',g=X,gxy=obj.obsm['spatial'][mask])
if __name__=='__main__':
    main()
