from transfer import *
def centers(X,y,k):
    H=np.eye(k)[y]
    return H.T@X/H.sum(0)[:,None]
def available(n,kind):
    if kind=='none':return None
    if kind=='topo':
        p=old/f'inputs/kernel_i{n}.npy'
        f=inputs/f'kernel_i{n}.npy'
        if not f.exists() and not p.exists():
            from kernel import compute
            compute((n,'i'))
        B=np.load(f if f.exists() else p)
    else:
        A=basegraph(n,'i')
        g=(A@A.T)/float(get(inputs/f'graph_i{n}.npz')['rho'])
        if kind=='overlap':B=g.toarray()
        elif kind=='walk':B=(g@g).toarray()
        elif kind=='direct':B=((A+A.T)*.5).toarray()
        elif kind=='self':B=((A+eye(len(A.indptr)-1))*.5).tocsr();B=(B@B.T).toarray()
        else:raise KeyError(kind)
    np.fill_diagonal(B,0)
    return np.asfortranarray(B)
def initial(X,C):
    return (2*X@C.T-(C*C).sum(1)).argmax(1)
def hw_cluster(X,C,B=None,beta=0.,alpha=0.,offset=0.,tau=0.,ridge=1.,warm=0,check=False,maxiter=10,adaptive=False,trace=False,metric='topo'):
    k,d=C.shape;N=len(X)
    scale=np.var(X,axis=0).sum();lam=ridge*N*scale/d
    if adaptive:
        y0=initial(X,C)
        scale=np.mean(np.sum((X-centers(X,y0,k)[y0])**2,axis=1))
    if tau==0:
        y,diag=transfers(X,C,B,beta,check=check,alpha=alpha,offset=offset,scalefactor=scale,delay=warm,maxiter=maxiter)
        return y,dict(iter=diag['iterations'],converged=diag['converged'],error=diag['error'],moves=diag['moves'])
    # Majorize concave log-det by its tangent in the total within-cluster scatter.
    y=initial(X,C)
    def scatter(y):
        M=centers(X,y,k);D=X-M[y]
        return M,D.T@D
    def obj(W,y):
        J=(1.-tau)*np.trace(W)+tau*lam*np.linalg.slogdet(W/lam+np.eye(d))[1]
        if beta:
            H=np.eye(k)[y]
            f=((1.+offset)*N/k/(H.sum(0)+offset*N/k))**alpha
            J-=.5*beta*scale*((H*(B@H)).sum(0)@f)
        return J
    M,W=scatter(y);moves=0;err=0.;done=0;W0=W.copy()
    hist=[]
    if check:last=obj(W,y)
    for t in range(maxiter):
        if t<warm:L=np.eye(d)
        else:
            current=W0 if metric=='fixed' else (np.diag(np.diag(W)) if metric=='diag' else W)
            P=(1.-tau)*np.eye(d)+tau*lam*np.linalg.inv(current+lam*np.eye(d))
            L=np.linalg.cholesky(P)
        # Cholesky evaluates Mahalanobis transfer costs for this sweep; keep the current memberships.
        v,info=transfers(X@L,M@L,B,beta,maxiter=1,initial=y,alpha=alpha,offset=offset,scalefactor=scale,check=check)
        M,W=scatter(v)
        moves+=info['moves']
        if check:
            val=obj(W,v);hist.append(val)
            if t>=warm and metric=='topo':assert val<=last+1e-7,(t,val,last)
            err=max(err,info['error']);last=val
        if np.array_equal(v,y) and t>=warm:done=1;break
        y=v
    return y,dict(iter=t+1,converged=done,error=err,moves=moves)
