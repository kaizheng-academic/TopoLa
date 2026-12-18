"""Only spatial coordinates are used to construct operators. No labels or layer estimates."""
from base import *
from scipy.linalg.lapack import dpotrf,dpotri
from scipy.sparse import diags
def basegraph(n,arm):
    d=np.load(inputs/f'{n}.npz')
    nn=d['gnn'] if arm=='g' else np.load(inputs/f'inn_{n}.npy')
    N=len(nn);k=nn.shape[1]
    W=csr_matrix((np.ones(N*k),nn.ravel(),np.arange(N+1)*k),shape=(N,N))
    if arm=='i':W=W.multiply(W.T).tocsr()
    deg=np.array(W.sum(1)).ravel()
    # A spot with no mutual neighbor receives no graph contribution.
    return diags(1/np.maximum(1,deg))@W
def compute(arg):
    n,arm=arg
    path=inputs/f'kernel_{arm}{n}.npy'
    if path.exists():return
    W=basegraph(n,arm)
    # Make A nonnegative with spectral norm one, hence all three controls have the same spectral norm.
    from scipy.sparse.linalg import eigsh
    GG=(W@W.T).tocsr()
    rho=eigsh(GG,k=1,which='LA',v0=np.ones(len(W.indptr)-1),return_eigenvectors=False,tol=1e-11)[0]
    G=GG/rho
    N=G.shape[0]
    M=G+eye(N)
    L,err=dpotrf(M.toarray(order='F'),lower=0,clean=0,overwrite_a=1);assert not err
    T,err=dpotri(L,lower=0,overwrite_c=1);assert not err
    U=np.triu(T); U+=np.triu(T,1).T
    A=2*(U+G.toarray()-np.eye(N))
    Z=np.random.default_rng(0).normal(size=(N,4))
    rel=np.linalg.norm(M@(A@Z)-2*(G@(G@Z)))/np.linalg.norm(Z)
    assert rel<1.e-10,rel
    np.save(path,A)
    target=inputs/f'graph_{arm}{n}.npz'
    if target.exists():
        assert np.isclose(float(np.load(target)['rho']),rho,rtol=1e-8)
    else:save(target,rho=rho,rel=rel)
    print(n,arm,rel,flush=True)
