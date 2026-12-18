from local_profiles import *
from iris import centers
def geometry_ir(n,X,fn,key,mode):
    if key=='native':return prepare(n,X,op=mode)
    W=sparse_support(fn(**graph_options(key)),75)
    # The covariance split requires a contraction. Use the extremal eigenpair,
    # not a fixed iteration count, for the small directional graph.
    from scipy.sparse.linalg import eigsh,LinearOperator
    L=LinearOperator(W.shape,matvec=lambda z:W@(W.T@z),dtype=np.float64)
    rho,Q=eigsh(L,k=1,which='LA',tol=1.e-10,v0=np.ones(len(X)))
    assert np.linalg.norm((L@Q[:,0])-rho[0]*Q[:,0])<1.e-7
    A=W/np.sqrt(rho[0]+1.e-8)
    U=X-X.mean(0)
    if mode=='tl':
        s=U.copy()
        for _ in range(26):
            s+=(U-s-A@(A.T@s))*(2/3)
        assert np.linalg.norm(s+A@(A.T@s)-U)<1.e-7*np.linalg.norm(U)
        v=2*(A@(A.T@U)-U+s)
    else:v=A@(A.T@U)
    return v-v.mean(0)-U,X.T@X

previous=dict(weight=.2,power=.15,pair=.005)
