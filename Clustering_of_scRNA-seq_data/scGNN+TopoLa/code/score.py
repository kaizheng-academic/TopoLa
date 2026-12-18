"""Score all seeds. Lambda selection uses only tuning-seed mean ARI. No per-metric or per-seed choice."""
import sys, numpy as np,pandas as pd,json,hashlib
from scipy.io import loadmat
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
base=Path(__file__).resolve().parents[1]
manifest=pd.read_csv(base/'inputs/verified.csv').set_index('dataset')
def metrics(y,z):
    m=np.unique(y,return_inverse=True)[1];n=np.unique(z,return_inverse=True)[1]
    k=n.max()+1
    c=np.bincount(m*k+n,minlength=k*(m.max()+1)).astype(float).reshape(-1,k)
    a,b=c.sum(0),c.sum(1)
    pairs=lambda v:np.sum(v*(v-1.))*.5
    N=len(y);r,s=pairs(a),pairs(b);e=r*s/(N*(N-1)/2)
    den=.5*(r+s)-e
    ari=(pairs(c)-e)/den if den else 1.
    def entropy(v):
        v=v[v>0]/N;return -v@np.log(v)
    x,w=entropy(a),entropy(b)
    mi=x+w-entropy(c)
    return ari,2*mi/(x+w) if x+w else 1.,mi/np.sqrt(x*w) if x*w else float(x+w==0),int(k)
def read(args):
    directory,n,ids,seeds=args
    y=np.load(base/f'checks/{n}.npy');assert len(y)==manifest.loc[n].cell_count
    rows=[]
    for slot in ids:
        f=directory/f'{n}_{slot:02d}.mat'
        d=loadmat(f,squeeze_me=True)
        assert d['name']==n and d['id']==slot and d['gamma']==1 and np.array_equal(d['seeds'],seeds)
        if slot:assert np.isclose(d['lambda'],10.**(slot-10),rtol=1.e-14,atol=0)
        assert d['labels'].shape==(len(y),len(seeds))
        for j,seed in enumerate(seeds):
            z=d['labels'][:,j]
            ar,nm,ng,c=metrics(y,z)
            rows.append(dict(dataset=n,seed=int(seed),slot=slot,lambda_value=d['lambda'],gamma=1.,n=len(y),ARI=ar,NMI=nm,NMI_geom=ng,clusters=c,modularity=d['Q'][j],edges=d['edges'],isolates=d['isolates']))
    return rows
def selected(t,grid,lock):
    rows=[]
    for n,d in grid.groupby('dataset'):
        level=d[d.slot>0].copy()
        if lock is None:
            pool=level[level.ARI>=level.ARI.max()-1.e-12].copy()
            pool['distance']=abs(pool.slot-10)
            idx=int(pool.sort_values(['distance','slot']).iloc[0].slot)
        else:idx=int(lock.loc[n,'slot'])
        row=dict(dataset=n,n=int(manifest.loc[n].cell_count),slot=idx,lambda_value=10.**(idx-10),gamma=1.)
        a=d[d.slot==0].iloc[0];b=d[d.slot==idx].iloc[0]
        for col in ['ARI','NMI','NMI_geom','clusters','isolates']:
            row[col+'_baseline']=a[col];row[col+'_TopoLa']=b[col]
            if col in ['ARI','NMI','NMI_geom']:
                row[col+'_delta']=b[col]-a[col]
                row[col+'_relative_pct']=100*(b[col]-a[col])/a[col] if a[col]!=0. else np.nan
        rows.append(row)
    return pd.DataFrame(rows)
def summary(best):
    out=[]
    for col in ['ARI','NMI','NMI_geom']:
        a,b=best[col+'_baseline'],best[col+'_TopoLa']
        p=best[col+'_relative_pct']
        out.append(dict(metric=col,datasets=len(a),baseline=a.mean(),TopoLa=b.mean(),delta=b.mean()-a.mean(),mean_relative_pct=p.mean(skipna=False),median_pct=p.median(),ratio_of_means=100*(b.mean()/a.mean()-1),wins=sum(b-a>1e-10),ties=sum(abs(b-a)<=1e-10),losses=sum(a-b>1e-10),min_base=a.min(),zero_base=int((a==0).sum()),small_base=int((a.abs()<.01).sum()),without_max_pct=p.drop(p.idxmax()).mean(skipna=False),joint=int(((best.ARI_delta>1e-10)&(best.NMI_delta>1e-10)).sum())))
    return pd.DataFrame(out)
def evaluate(tag,branch,partial=False,seed=0,count=5):
    path=base/f'results/{tag}_{branch}_{seed}'
    lock=None if seed==0 else pd.read_csv(base/f'results/{tag}_{branch}_0/best.csv').set_index('dataset')
    jobs=[]
    for n in manifest.index:
        slots=list(range(20)) if lock is None else [0,int(lock.loc[n,'slot'])]
        if all((path/f'{n}_{i:02d}.mat').exists() for i in slots):
            jobs.append((path,n,slots,np.arange(seed,seed+count)))
    if not partial:assert len(jobs)==len(manifest)>0
    if not jobs:return
    with ThreadPoolExecutor(3) as ex:h=pd.DataFrame(sum(list(ex.map(read,jobs)),[]))
    assert not h.duplicated(['dataset','seed','slot']).any()
    grid=h.groupby(['dataset','slot'],as_index=False).mean(numeric_only=True).drop(columns='seed')
    best=selected(h,grid,lock)
    s=summary(best)
    print(tag,branch,len(jobs),s[['metric','baseline','TopoLa','delta','mean_relative_pct','median_pct','wins','ties','losses','joint','min_base']].round(6).to_string(index=False),flush=True)
    if not partial:
        for filename,table in [('per_seed',h),('grid',grid),('best',best),('summary',s)]:table.to_csv(path/f'{filename}.csv',index=False)
        best[['dataset','slot']].to_csv(path/'frozen.csv',index=False)
    return h,grid,best,s
if __name__=='__main__':
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument('first_seed', type=int, choices=(0,5))
    evaluate('quick','direct',seed=parser.parse_args().first_seed)
