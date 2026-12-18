from pathlib import Path
from collections import defaultdict
from statistics import mean
from math import isclose, isfinite
import csv
import argparse

ROOT = Path(__file__).resolve().parent


def table(name):
    with (ROOT / (name + '.csv')).open(newline='', encoding='utf-8-sig') as f:
        return list(csv.DictReader(f))


def require(test, context):
    if not test:
        raise ValueError(context)


def equal(observed, expected, context, tol=1e-9):
    require(isclose(float(observed), float(expected), abs_tol=tol, rel_tol=0),
            f'{context}: {observed} vs {expected}')


def index(rows, *cols):
    out = {tuple(r[c] for c in cols): r for r in rows}
    require(len(out) == len(rows), f'Duplicate keys for {cols}')
    return out


def grouped(rows, *cols):
    out = defaultdict(list)
    for r in rows:
        out[tuple(r[c] for c in cols)].append(r)
    return out


def report(name, rows, metric, expected):
    x, y = [[float(r[metric + '_' + arm]) for r in rows] for arm in ('baseline','TopoLa')]
    require(all(isfinite(t) for t in x+y) and all(x), name + ' invalid baseline or score')
    pct = mean(100*(b-a)/a for a,b in zip(x,y))
    print(f'{name:18} {metric:12} {len(x):2}   {mean(x):.4f}   {mean(y):.4f}  {pct:.2f}%')
    equal(round(pct,2), expected, name+' '+metric)


def e1():
    for method, goals in [('SIMLR',(13.59,39.60)),('scGNN',(19.28,4.65)),('Seurat',(19.42,8.22))]:
        pairs = table(method)
        require(len(index(pairs,'dataset')) == 30, method)
        if method!='Seurat':
            require(sum(int(r['cells']) for r in pairs)==24506,method+' cells')
            slot = 'lambda_id' if method=='SIMLR' else 'slot'
            settings = table('SIMLR_seeds' if method=='SIMLR' else 'scGNN_select')
            selection = grouped(settings,'dataset',slot)
            eval_rows = selection if method=='SIMLR' else grouped(table('scGNN_seeds'),'dataset',slot)
            start = 0 if method=='SIMLR' else 5
            require(len(selection)==600 and len(eval_rows)==(600 if start==0 else 60),method+' grid')
            for pair in pairs:
                n = pair['dataset']
                scores = {}
                for i in range(20):
                    seedset = selection[n,str(i)]
                    require(sorted(int(r['seed']) for r in seedset)==list(range(5)), n+' tuning')
                    require(all(float(r['gamma'])==1 for r in seedset),n+' gamma')
                    if i:
                        scores[i]=mean(float(r['ARI']) for r in seedset)
                best = min((i for i in scores if scores[i]>=max(scores.values())-1e-12),
                           key=lambda i:(abs(i-10),i))
                equal(pair['lambda'],10.**(best-10),n+' selected scale',0)
                for arm, i in [('baseline',0),('TopoLa',best)]:
                    rows = eval_rows[n,str(i)]
                    require(sorted(int(r['seed']) for r in rows)==list(range(start,start+5)),n+' seeds')
                    for key in ['ARI','NMI']:
                        equal(mean(float(r[key]) for r in rows), pair[key+'_'+arm], method+' '+n+' '+key)
        for m,v in zip(['ARI','NMI'],goals):
            report(method,pairs,m,v)


def e3():
    for method, groups, goals in [('GraphST',20,(9.42,2.87)),('IRIS',40,(8.46,4.02))]:
        pairs = [r for r in table('DLPFC') if r['method']==method]
        data = grouped(table(method+'_groups'),'slice')
        require(len(index(pairs,'slice'))==len(data)==12,method)
        for r in pairs:
            n = r['slice']
            rows = data[n,]
            for arm,k in [('baseline','base'),('TopoLa','effective' if method=='GraphST' else 'update')]:
                for m in ['ARI','NMI']:
                    if method=='IRIS':
                        vals={int(t['batch']):float(t[m]) for t in rows if t['key']==k}
                        first=vals[0]
                        require(len(rows)==2*groups, n)
                    else:
                        vals={key:float(t[m+'_'+k]) for key,t in index(rows,'test','rep','batch').items()}
                        first=vals['adaptive_g','0','0']
                    require(len(vals)==int(r['groups'])==groups,n+' groups')
                    equal(mean(vals.values()), r[m+'_'+arm], n+' '+arm+' '+m)
                    equal(first,r['map_'+m+'_'+arm],n+' displayed group '+m)
        for m,v in zip(['ARI','NMI'],goals):
            report(method,pairs,m,v)


def e4(path):
    pairs=table('spatial_multiomics')
    ref=index(pairs,'method','dataset')
    require(len(ref)==8,'E4 pairs')
    for k,v in [('mclust',15.42),('louvain',44.92)]:
        report('Spatial multiomics',pairs,k+'_ARI',v)
    if path:
        with path.open(newline='') as f:
            replay = list(csv.DictReader(f))
        checked=set()
        for r in replay:
            if r['scale']!='baseline' and int(r['selected'])!=1:
                continue
            method,ds,b = r['method'],r['dataset'],r['backend']
            pair=ref[method,ds]
            arm = 'baseline' if r['scale']=='baseline' else 'TopoLa'
            key=(method,ds,b,arm)
            require(key not in checked,str(key))
            checked.add(key)
            for m in (['ARI'] if b=='mclust' else ['ARI','NMI','AMI','accuracy']):
                equal(r[m],pair[b+'_'+m+'_'+arm],str(key)+' '+m,1e-7)
        require(len(checked)==32, 'Provide all eight pairs for both backends')
        print('Verified 32 baseline and enhanced E4 score records.')


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--e4',type=Path,help='Compare all replayed E4 scores with the archive')
    args=parser.parse_args()
    print('Method             Metric        n   Initial  TopoLa  Mean change')
    e1()
    e3()
    e4(args.e4)
