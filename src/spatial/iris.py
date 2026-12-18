"""Hartigan-Wong updates with a TopoLa-weighted within-cluster scatter."""
from seeds import *
from hw_opt import centers,available,initial,hw_cluster
from transfer import transfers
from scipy.sparse.linalg import splu
def prepare(n,X,op='tl'):
    E0=X-X.mean(0)
    A=basegraph(n,'i')
    G=(A@A.T)/float(get(inputs/f'graph_i{n}.npz')['rho'])
    if op=='tl':
        M=2*(G@E0-E0+splu((G+eye(len(X))).tocsc(),permc_spec='MMD_AT_PLUS_A',diag_pivot_thresh=0).solve(E0))
    elif op=='raw':M=G@E0
    elif op=='direct':M=A@E0
    elif op=='none':M=E0
    else:raise KeyError(op)
    V=X.T@X
    return M-M.mean(0)-E0,V
def fit(X,C,graph,B=None,weight=.2,ridge=4.,shrink=1.,pair=0.,warm=0,maxiter=35,diag=False,check=False,power=0.,snr=0.,floor=.02,profile=None,amount=0.,initial_memberships=None):
    k,p=C.shape;N=len(X);s=np.var(X,axis=0).sum();lam=ridge*N*s/p
    # Row i's total distance to all centers always uses the same input initialization.
    y=initial(X,C) if initial_memberships is None else initial_memberships.copy()
    V=graph[1]
    delta=graph[0]
    Y=X+weight*delta
    R0=np.eye(p)
    if power or snr:
        v=np.var(X,axis=0)
        signal=np.var(X+delta,axis=0)/np.maximum(v,1e-15)
        d=(v/v.mean()+floor)**power/(signal+floor)**snr
        R0=np.diag(d*(v/d).sum()/v.sum())
    E=V-Y.T@Y;E=(E+E.T)*.5
    if check:assert np.linalg.eigvalsh(E).min()>-1e-7
    converged=0;err=0.;total=0
    if profile is not None:aux=profile*np.sqrt(amount*s)
    def current(y):
        mu=centers(Y,y,k)
        D=Y-mu[y]
        return mu,E+D.T@D
    def loss(S,y):
        v=(1-shrink)*np.trace(S)+shrink*lam*np.linalg.slogdet(R0+S/lam)[1]
        if pair:
            H=np.eye(k)[y]
            v-=.5*pair*s*np.sum(H*(B@H))
        if profile is not None:
            Caux=centers(aux,y,k)
            v+=np.sum((aux-Caux[y])**2)
        return v
    M,S=current(y)
    if check:last=loss(S,y)
    for it in range(1,maxiter+1):
        if it<=warm:
            Z=X;U=centers(X,y,k)
        else:
            S0=np.diag(np.diag(S)) if diag else S
            P=(1.-shrink)*np.eye(p)+shrink*lam*np.linalg.inv(S0+lam*R0)
            L=np.linalg.cholesky(P)
            Z=Y@L;U=M@L
        if profile is not None and it>warm:
            Z=np.c_[Z,aux];U=np.c_[U,centers(aux,y,k)]
        v,h=transfers(Z,U,B,pair,maxiter=1,initial=y,scalefactor=s,check=check)
        total+=h['moves']
        M,S=current(v)
        if check:
            f=loss(S,v)
            if it>warm and not diag:
                assert f<=last+1.e-7,(it,f,last)
            last=f;err=max(err,h['error'])
        if np.array_equal(v,y) and it>warm:converged=1;break
        y=v
    return y,dict(iter=it,converged=converged,error=err,moves=total)
