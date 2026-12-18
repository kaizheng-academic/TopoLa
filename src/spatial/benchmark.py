"""Run paired clustering on the frozen spot representations."""
import argparse
from pathlib import Path
import subprocess
import sys
import tempfile
import numpy as np
import pandas as pd
from sklearn.metrics import adjusted_rand_score, normalized_mutual_info_score
from threadpoolctl import threadpool_limits
from base import here, inputs, names, out, root, get
from kernel import basegraph, compute
from graphopt import channels, view, fit_one
from models import gscores
from block import inference
from choose import structural
GRAPH = [('adaptive_g', 0, 5101, 25), ('adaptive_g', 42, 5201, 10),
         ('adaptive_g', 43, 5301, 10), ('adaptive2_g', 0, 8101, 20),
         ('adaptive2_g', 42, 8201, 10), ('adaptive2_g', 43, 8301, 10),
         ('confirm_g', 0, 9101, 15)]


def starts(arm, data, seeds):
    k = int(data['K'])
    with tempfile.TemporaryDirectory() as d:
        tmp = Path(d)
        for name in (['g'] if arm == 'g' else ['i','c']):
            a = data['C' if name == 'c' else name]
            with (tmp / (name + '.bin')).open('wb') as f:
                np.asarray(a.shape, dtype='<i4').tofile(f)
                np.ascontiguousarray(a, dtype='<f8').tofile(f)
        def run(script, group):
            subprocess.run(['Rscript','--vanilla',str(here / script),d,str(k),
                            *map(str,group)], check=True, stdout=subprocess.DEVNULL)
        def read(key):
            return np.fromfile(tmp / key, dtype='<f8')
        if arm == 'i':
            run('irisstart.R', seeds)
            return [dict(C=read(f'{s}_C').reshape(k,-1),
                         km=read(f'{s}_y').astype(int)) for s in seeds]
        res = []
        for s in seeds:
            run('initialize.R', [s])
            res.append({key:read(key).reshape(-1,k) for key in ('init','post')})
        return res


def graphst(n, data, initial, seeds):
    configs = dict(base=dict(start='init'),
                   effective=dict(b=6., mutual=.25, anchorwt=.5,
                                  profile=dict(key='invariant', r=4),
                                  channel=.30, reg=.3, effective=True))
    ch = channels(data, configs)
    W = basegraph(n, 'g')
    chosen = []
    for key, config in configs.items():
        ctx, kwargs = view(n, data, ch, config)
        fits = fit_one(data, initial, ctx, kwargs, key=='base')
        if not all(d['conv'] for _,_,d in fits):
            raise ArithmeticError('EEE iteration limit')
        scores = [gscores(a,y,int(data['K']),data,W) for a,y,_ in fits]
        rank = np.array([a['rank'] for a in scores])
        stability = rank - 2 * np.array([a['cov'] for a in scores])
        if key == 'base':
            parent = stability
        idx = int(np.argmax(rank + .30 * (parent - stability)))
        chosen.append((seeds[idx],fits[idx][1]))
    return chosen


def iris(n, data, initial, seeds):
    _, fits = inference(n,seeds,starts=initial)
    chosen = []
    for lab in ([z['km'] for z in initial],[fits[f'update_{s}'] for s in seeds]):
        bank = {s:y for s,y in zip(seeds,lab)}
        score = structural(n,'i',bank,seeds)
        winner = max(seeds,key=lambda s:score[s]['tlsum'])
        chosen.append((winner,bank[winner]))
    return chosen


def evaluate(n, arm, chosen, meta):
    # The fit and the choice of starts are complete before loading annotations.
    truth = get(root/'checks'/f'truth_{n}.npz')[arm]
    mask = truth >= 0
    for tag,(seed,y) in zip(('baseline','TopoLa'),chosen):
        meta['seed_'+tag] = seed
        meta['ARI_'+tag] = adjusted_rand_score(truth[mask],y[mask])
        meta['NMI_'+tag] = normalized_mutual_info_score(truth[mask],y[mask])
    return meta


def run(method):
    p = argparse.ArgumentParser()
    p.add_argument('--slice', choices=names)
    p.add_argument('--first-group',action='store_true')
    args = p.parse_args()
    arm = {'GraphST':'g','IRIS':'i'}[method]
    out.mkdir(exist_ok=True)
    if arm=='i' and not (here/'hw_iter.so').exists():
        subprocess.run([sys.executable,str(here/'build_iter.py')],check=True)
    plan = GRAPH if arm=='g' else [('fresh',0,10101,200)]
    for n in ([args.slice] if args.slice else names):
        records = []
        if arm == 'i':
            compute((n,arm))
        for tag,rep,first,count in plan:
            data = get(inputs/f'{n}.npz')
            if rep:
                data['g'] = np.load(inputs/f'rep_{rep}_{n}.npy')
            seeds = list(range(first,first+(5 if args.first_group else count)))
            init = starts(arm,data,seeds)
            for j in range(0,len(seeds),5):
                ss = seeds[j:j+5]
                with threadpool_limits(limits=1):
                    result = (graphst if arm=='g' else iris)(n,data,init[j:j+5],ss)
                meta = dict(method=method,slice=n,test=tag,rep=rep,batch=j//5)
                records.append(evaluate(n,arm,result,meta))
                np.savez_compressed(out/f'{method}_{n}_{ss[0]}.npz',
                                    baseline=result[0][1],TopoLa=result[1][1])
            if args.first_group:
                break
        table = pd.DataFrame(records)
        label = 'first' if args.first_group else 'all'
        table.to_csv(out/f'{method}_{n}_{label}.csv',index=False)
        print(method,n,len(records),table.filter(regex='^(ARI|NMI)').mean().to_dict(),flush=True)
