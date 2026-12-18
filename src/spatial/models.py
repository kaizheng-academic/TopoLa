from topology import *
from refine import calc_em,context
from quality import nmut
from iris import fit,prepare,hw_cluster,available
from choose import structural

gprev=dict(b=6.,mutual=.25,anchorwt=.5)
iprev=dict(weight=.15,ridge=4.,pair=.005)
def gram(ctx,Z):
    V=np.hstack([s['post'] for s in Z])/np.sqrt(len(Z))
    ctx['basis']=V
    ctx['kernel']=np.linalg.inv(V.T@V+len(V)/Z[0]['init'].shape[1]*np.eye(V.shape[1]))
def contexts(n,X,W,kind,config):
    ctx=context(n,X)
    A=scale(W);ctx['A']=A;ctx['AT']=A.T.tocsr()
    if kind in ('both','info'):
        ctx['W']=W;ctx['WT']=W.T.tocsr()
    if kind=='info':
        A=context(n,X)['A'];ctx['A']=A;ctx['AT']=A.T.tocsr()
    if any(c.get('smooth',0) for c in config):
        ctx['S']=A@(A.T@X)
        ctx['V2']=X.T@((A@(A.T@np.ones(len(X))))[:,None]*X)/len(X)
    return ctx

def gscores(r,h,k,d,W):
    Z=np.eye(k)[r];Y=np.eye(k)[h];Q=W@Z
    st=nmut(Z.T@Y);nei=nmut(Q.T@Q)
    cov=int(np.unique(h).size==k)
    return dict(rank=2.*cov+.75*st+.25*nei,st=st,nei=nei,cov=cov)
