"""Score the paired partitions for seeds 5 through 9."""
import numpy as np
import pandas as pd
from scipy.io import loadmat
from pathlib import Path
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


def evaluate():
    folder = base / 'results/quick_direct_5'
    settings = pd.read_csv(base / 'settings.csv').set_index('dataset', verify_integrity=True)
    seeds = np.arange(5, 10)
    records = []
    if manifest.empty or not manifest.index.is_unique:
        raise ValueError('Expected one manifest row per dataset')
    for name in manifest.index:
        y = np.load(base / f'checks/{name}.npy').reshape(-1)
        penalty = settings.loc[name, 'lambda']
        for arm in ('baseline', 'TopoLa'):
            d = loadmat(folder / f'{name}_{arm}.mat', squeeze_me=True)
            if not (d['name'] == name and d['method'] == arm and d['gamma'] == 1
                    and np.array_equal(d['seeds'], seeds)
                    and np.isclose(d['lambda'], penalty, rtol=1e-14, atol=0)
                    and len(y) == manifest.loc[name, 'cell_count']
                    and d['labels'].shape == (len(y), len(seeds))):
                raise ValueError(f'Inconsistent partition for {name} {arm}')
            for j, seed in enumerate(seeds):
                ari, nmi, geom, count = metrics(y, d['labels'][:, j])
                records.append(dict(dataset=name, arm=arm, seed=seed,
                                    lambda_value=penalty if arm == 'TopoLa' else None,
                                    gamma=1, n=len(y), ARI=ari, NMI=nmi, NMI_geom=geom,
                                    clusters=count, modularity=d['Q'][j],
                                    edges=d['edges'], isolates=d['isolates']))
    scores = pd.DataFrame(records)
    scores.to_csv(folder / 'per_seed.csv', index=False)
    values = scores.groupby(['dataset', 'arm'])[['ARI','NMI','NMI_geom']].mean().unstack()
    values.columns = ['_'.join(key) for key in values.columns]
    pairs = manifest[['cell_count']].rename(columns={'cell_count':'cells'}).join(settings[['lambda']]).join(values)
    pairs.to_csv(folder / 'Result.csv')
    summary = []
    for metric in ('ARI', 'NMI', 'NMI_geom'):
        a, b = pairs[metric+'_baseline'], pairs[metric+'_TopoLa']
        delta = 100 * (b-a) / a.replace(0, np.nan)
        summary.append(dict(metric=metric, datasets=len(a), baseline=a.mean(), TopoLa=b.mean(),
                            mean_relative_pct=delta.mean(skipna=False)))
    pd.DataFrame(summary).to_csv(folder / 'summary.csv', index=False)


if __name__ == '__main__':
    evaluate()
