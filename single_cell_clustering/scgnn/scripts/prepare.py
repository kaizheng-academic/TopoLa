from pathlib import Path
import numpy as np, pandas as pd,hashlib
from scipy.io import loadmat
from scipy.sparse import issparse
from concurrent.futures import ThreadPoolExecutor
x=Path(__file__).resolve().parents[1]
import os, sys
input_dir=Path(os.environ.get('TOPOLA_DATA',x/'data'))
for folder in ('inputs','checks','rebuild','logs','results'):
    (x/folder).mkdir(exist_ok=True)
def process(row):
    n=row.dataset;path=input_dir/f'{n}.mat'
    h=hashlib.sha256(path.read_bytes()).hexdigest()
    if h!=row.input_sha256: raise ValueError(f'{n} does not match manifest.csv')
    d=loadmat(path,variable_names=['in_X','labs'])
    A=d['in_X'];y=d['labs'].ravel()
    if issparse(A):A=A.toarray()
    assert len(y)==A.shape[1]==row.cell_count and np.unique(y).size==row.upstream_c and np.isfinite(A).all()
    assert A.min()>=0,(n,A.min())
    # Retain every input column. As in the CSV preprocessing, filter on detection across cells,
    # rank genes by raw variance, then apply log(1+x) to the selected features.
    keep=np.flatnonzero(np.count_nonzero(A,axis=1)/len(y)>=(1-.99))
    var=np.var(A[keep].astype(np.float64),axis=1,ddof=1)
    sel=keep[np.argsort(var,kind='stable')[-2000:]]
    X=np.ascontiguousarray(np.log1p(A[sel].astype(np.float64)).T.astype('float32'))
    assert np.isfinite(X).all() and X.shape[0]==len(y)
    ids=np.arange(len(y),dtype=int)
    with (x/f'inputs/{n}.npz').open('xb') as fo:np.savez_compressed(fo,X=X,rows=ids,genes=sel)
    with (x/f'checks/{n}.npy').open('xb') as fo:np.save(fo,y)
    item=dict(dataset=n,sha256=h,genes=A.shape[0],retained=len(sel),cell_count=len(y),classes=row.upstream_c,minimum=float(A.min()),maximum=float(A.max()),zero_subset=int((X.sum(1)==0).sum()),distinct=len(np.unique(X,axis=0)))
    print(n,len(y),len(sel),item['zero_subset'],item['distinct'],flush=True)
    return item
if __name__=='__main__':
    t=pd.read_csv(x/'manifest.csv')
    assert len(t)==t.dataset.nunique()==30
    if len(sys.argv)>1:
        t=t[t.dataset.isin(sys.argv[1:])]
        if set(t.dataset)!=set(sys.argv[1:]): raise ValueError('Unknown dataset')
    with ThreadPoolExecutor(3) as ex:rows=list(ex.map(process,t.itertuples()))
    pd.DataFrame(rows).to_csv(x/'inputs/verified.csv',index=False)
    print('ALL INPUTS MATCH',sum(r['cell_count'] for r in rows))
