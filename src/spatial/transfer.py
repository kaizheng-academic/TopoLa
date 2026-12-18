from common import *
import ctypes as ct
def hw(*args):
    lib=ct.CDLL(str(here/'hw_iter.so'))
    f=lib.kmns_
    f.argtypes=[ct.c_void_p]*27
    f.restype=None
    f(*args)
def transfers(X,C0,B=None,beta=0.,maxiter=10,check=True,delay=0,initial=None,alpha=0.,offset=0.,scalefactor=1.):
    # R 4.5.3 AS136, both OPTRA and QTRAN use the exact change in regularized within-cluster SSE.
    X=np.asfortranarray(X,dtype=np.float64)
    C=C0.copy(order='F')
    m,n=X.shape;k=len(C)
    newi=lambda t:np.zeros(t,dtype=np.int32)
    newf=lambda t:np.zeros(t,dtype=np.float64,order='F')
    iv=lambda v:np.array([v],np.int32)
    idx=newi(m); tr=newi(k+1);tr[0]=50*m
    rounds=iv(maxiter);fail=iv(0);wss=newf(k); moves=iv(0);gain=newf(1)
    U=newf((m,k))
    assert np.isfinite(C).all() and C.shape==(k,n)
    strength=beta*scalefactor
    if B is None:
        B=newf(1)
        assert strength==0.
    else:
        assert B.shape==(m,m) and B.dtype==np.float64 and B.flags.f_contiguous and (B.diagonal()==0).all()
    ary=[X,iv(m),iv(n),C,iv(k),idx,newi(m),newi(k),newf(k),newf(k),newi(k),newf(m),tr,newi(k),rounds,wss,fail,B,U,np.array([strength],np.float64),moves,gain]
    first=newi(m)
    ary.extend([iv(delay),first])
    seed=newi(m) if initial is None else np.ascontiguousarray(initial+1,dtype=np.int32)
    F=(((1.+offset)*m/k)/(np.maximum(1,np.arange(m+2))+offset*m/k))**alpha
    ary.extend([F,newf(k),seed])
    hw(*[a.ctypes.data for a in ary])
    if fail[0]==4 and (beta>0.0 or initial is not None):
        # Expand only the quick-transfer safety counter. Same start, same objective and outer iterations.
        import transfer_extended
        return transfer_extended.transfers(X,C0,B if beta else None,beta,maxiter,check,delay,initial,alpha,offset,scalefactor)
    assert fail[0] in (0,2),fail
    y=idx.astype(int)-1
    assert y.min()==0 and len(np.unique(y))==k
    diff=0.
    if check:
        # Verify that the sum of transfer improvements equals the end-to-end objective change.
        H=np.eye(k)[y]
        start=np.eye(k)[first-1]
        if delay==0 and initial is None:assert np.array_equal(first-1,(2*X@C0.T-(C0*C0).sum(1)).argmax(1))
        def obj(H):
            centers=H.T@X/H.sum(0)[:,None]
            val=np.sum((X-H@centers)**2)
            if beta:val-=.5*strength*(np.sum(H*(B@H),axis=0)@F[H.sum(0).astype(int)])
            return val
        diff=abs(obj(start)-obj(H)-gain[0])
        assert diff<1e-7,(diff,moves,gain)
    return y,dict(iterations=int(rounds[0]),converged=int(not fail[0]),moves=int(moves[0]),gain=gain[0],error=diff)
