"""Evaluate scoring criteria within equal-sized sets of starts. Only X, predictions, neighborhood matrix and K enter scoring."""
from common import *
from scipy.linalg import cho_factor,cho_solve
def structural(n,arm,Y,keys):
    z=old/f'inputs/kernel_{arm}{n}.npy'
    if not z.exists():
        from kernel import compute
        compute((n,arm))
        z=inputs/f'kernel_{arm}{n}.npy'
    T=np.load(z,mmap_mode='r')
    A=basegraph(n,arm)
    rho=float(get(inputs/f'graph_{arm}{n}.npz')['rho'])
    G=A@A.T/rho
    st={};k=int(np.load(inputs/f'{n}.npz')['K'])
    uniq={}
    for key in keys:uniq.setdefault(Y[key].tobytes(),[]).append(key)
    ls=[a[0] for a in uniq.values()]
    for off in range(0,len(ls),18):
        sub=ls[off:off+18]
        H=np.hstack([np.eye(k)[Y[name]] for name in sub])
        d=H.sum(0).reshape(-1,k);p=d/d.sum(1)[:,None]
        out={}
        for tag,W in [('tl',T),('raw',G)]:
            weights=(H*(W@H)).sum(0).reshape(-1,k)
            per=weights/np.maximum(d,1)
            out[tag+'sum']=weights.sum(1)/len(H)
            out[tag+'avg']=per.mean(1)
            out[tag+'min']=per.min(1)
            out[tag+'geom']=np.log(np.maximum(per,1e-9)).mean(1)
            out[tag+'half']=(per*np.sqrt(p)).sum(1)/np.sqrt(p).sum(1)
        for i,key in enumerate(sub):
            for alias in uniq[Y[key].tobytes()]:st[alias]={z:float(a[i]) for z,a in out.items()}
    return st
