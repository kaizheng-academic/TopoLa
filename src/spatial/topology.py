"""Construct competing kernels from the same spot positions and features. No labels, tissue axes or external files."""
from seeds import *
from functools import lru_cache
from scipy.sparse import eye as speye
from scipy.sparse.linalg import eigsh

def norm(M):
    return diags(1/np.maximum(M.sum(1).A1,1.e-12))@M

def scale(M):
    v=np.ones(M.shape[0],float)
    for _ in range(35):
        v=M@(M.T@v);v/=np.linalg.norm(v)
    return M/np.linalg.norm(M.T@v)

def smooth(W,X,t):
    z=X
    for _ in range(t):z=W@z
    return z

def operator(xy,X):
    tree=cKDTree(xy);xy=(xy-xy.mean(0))/np.median(tree.query(xy,2)[0][:,1])
    tree=cKDTree(xy);N=len(xy)
    ed=tree.query_pairs(1.15,output_type='ndarray')
    Q=csr_matrix((np.ones(len(ed)),ed.T),shape=(N,N))
    P=norm(Q+Q.T+eye(N));i,j=P.nonzero()
    delta=xy[j]-xy[i];M=np.zeros((N,2,2))
    np.add.at(M,i,delta[:,:,None]*delta[:,None,:]);M+=np.eye(2)*.02
    @lru_cache(None)
    def values(time,method):
        Z=X-X.mean(0)
        if method=='unit':Z=Z/np.maximum(Z.std(0),1e-10)
        if method=='root':Z=Z/np.maximum(Z.std(0),1e-10)**.5
        return smooth(P,Z,time)
    @lru_cache(None)
    def tensor(time,method,avg):
        Z=values(time,method)
        v=np.zeros((N,2,Z.shape[1]))
        np.add.at(v,i,delta[:,:,None]*(Z[j]-Z[i])[:,None,:])
        grad=np.linalg.solve(M,v)
        U=grad@grad.transpose(0,2,1)
        D=smooth(P,U.reshape(N,4),avg).reshape(N,2,2)
        eig,vec=np.linalg.eigh(D)
        axis=vec[:,:,1]
        coherence=(eig[:,1]-eig[:,0])/(eig.sum(1)+1e-15)
        return axis,coherence
    @lru_cache(None)
    def neighbors(count):
        dist,u=tree.query(xy,k=min(count+1,N))
        return u[:,1:],dist[:,1:]**2
    def generate(count=128,time=8,method='raw',avg=16,width=1.5,extent=6.,feature=0.,coh=.5,kind='anis'):
        nbr,dist2=neighbors(count)
        if kind=='plain':
            weight=np.exp(-.5*dist2/(extent**2))
        else:
            axis,c=tensor(time,method,avg)
            offset=xy[nbr]-xy[:,None,:]
            across=np.einsum('nki,ni->nk',offset,axis)**2
            across2=np.einsum('nki,nki->nk',offset,axis[nbr])**2
            axis_cost=.5*(across+across2)
            certainty=np.sqrt(c[:,None]*c[nbr])
            ratio=coh*certainty+(1-coh)
            d2=dist2/extent**2+(1/width**2-1/extent**2)*(axis_cost*ratio+dist2*(1-ratio)*.5)
            weight=np.exp(-.5*d2)
        if feature>0:
            z=values(time,method)
            # Normalize by typical squared disagreement on the first ring.
            var=np.median(((z-z[nbr[:,0]])**2).sum(1))+1e-12
            for first in range(0,N,96):
                b=slice(first,first+96)
                r=((z[b,None,:]-z[nbr[b]])**2).sum(2)
                weight[b]*=np.exp(-.5*r/(var*feature**2))
        weight[weight<.002]=0
        A=csr_matrix((weight.ravel(),nbr.ravel(),np.arange(N+1)*nbr.shape[1]),shape=(N,N))
        A.eliminate_zeros()
        return norm(A+eye(N))
    return generate,P
def sparse_support(W,k=80):
    if W.nnz<=W.shape[0]*k:return W
    V=W.tocsr()
    vals=np.empty((W.shape[0],k)); idx=np.empty_like(vals,dtype='int32')
    for j in range(W.shape[0]):
        sl=slice(V.indptr[j],V.indptr[j+1]);a=V.data[sl];ids=V.indices[sl]
        if len(a)>k:
            choice=np.argpartition(a,-k)[-k:];a=a[choice];ids=ids[choice]
        vals[j]=0;idx[j]=j;vals[j,:len(a)]=a;idx[j,:len(a)]=ids
    M=csr_matrix((vals.ravel(),idx.ravel(),np.arange(W.shape[0]+1)*k),shape=W.shape)
    M.eliminate_zeros()
    return norm(M)
def graph_options(name):
    if name=='iso':return dict(count=120,extent=3.,kind='plain')
    if name.startswith('sim'):return dict(count=150,time=7,extent=5.,kind='plain',feature=float(name[3:]))
    _,t,w,r,f,c,m=name.split('_')
    return dict(time=int(t),width=float(w),extent=float(r),count=min(1600,int(22*float(r)**2)),
        feature=float(f),avg=int(c),method=m,coh=.25)
def transformed(W,X):
    A=scale(W)
    G=A@A.T
    # 2 T(A) A^T X from a well-conditioned fixed-point solve (spectrum of G in [0,~1]).
    V=X.copy(); u=G@X
    for _ in range(26):V+=(X-V-G@V)*(2/3)
    rel=np.linalg.norm(X-V-G@V)/(np.linalg.norm(X)+1.e-16)
    if rel>1.e-8:raise ArithmeticError(rel)
    return 2*(u-X+V)
