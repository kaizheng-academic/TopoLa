"""Spatial contrast features computed solely from the representation being clustered and observed coordinates."""
from models import *
from scipy.ndimage import gaussian_filter1d
def normalize(Z):
    V=Z-Z.mean(0)
    return V/np.sqrt((V*V).sum()/len(V)+1e-16)
def patches(X,xy):
    # Local direction of largest multivariate expression change. Consistent sign by local averaging.
    Y=normalize(X);N=len(Y)
    T=cKDTree(xy);z=(xy-xy.mean(0))/np.median(T.query(xy,2)[0][:,1]);T=cKDTree(z)
    i,j=T.query_pairs(1.15,output_type='ndarray').T
    adj=csr_matrix((np.ones(len(i)),(i,j)),shape=(N,N));P=norm(adj+adj.T+eye(N))
    u,v=P.nonzero()
    h=z[v]-z[u];l=np.zeros((N,2,2));np.add.at(l,u,h[:,:,None]*h[:,None,:]);l+=np.eye(2)*.01
    def avg(Z,t):
        for _ in range(t):Z=P@Z
        return Z
    @lru_cache(None)
    def axis(t):
        A=avg(Y,t)
        b=np.zeros((N,2,A.shape[1]));np.add.at(b,u,h[:,:,None]*(A[v]-A[u])[:,None,:])
        J=np.linalg.solve(l,b);J=J@J.transpose(0,2,1)
        S=avg(J.reshape(N,4),max(16,3*t)).reshape(N,2,2)
        D=S/(np.trace(S,axis1=1,axis2=2)[:,None,None]+1.e-12)
        vec=np.tile(np.linalg.eigh(D.mean(0))[1][:,-1],(N,1))
        for _ in range(40):
            vec=P@np.einsum('nij,nj->ni',D,vec)
            vec/=np.maximum(np.linalg.norm(vec,axis=1,keepdims=True),1e-14)
        for _ in range(18):vec=P@vec
        return vec/np.maximum(np.linalg.norm(vec,axis=1,keepdims=True),1e-14)
    @lru_cache(None)
    def measure(t,at,across,along):
        ax=axis(t)
        # Local neighborhoods sampled on the two sides of a spot. The spatial graph is never labeled.
        center=z+ax*at
        dist,nbr=T.query(center,96)
        dp=z[nbr]-center[:,None,:]
        proj=np.einsum('nj,nij->ni',ax,dp)
        neg=.5*(dist**2/along**2+proj**2*(1/across**2-1/along**2))
        weights=np.exp(-(neg-neg.min(1,keepdims=True)))
        B=csr_matrix((weights.ravel(),nbr.ravel(),np.arange(N+1)*nbr.shape[1]),shape=(N,N))
        return norm(B)@Y
    @lru_cache(None)
    def stats(t,r,sigma=1.5):
        center=measure(t,0,sigma,4.)
        left=measure(t,-r,sigma,4.);right=measure(t,r,sigma,4.)
        diff=right-left
        return {'ctr':normalize(center),'near':normalize(avg(Y,4)),'far':normalize(avg(Y,40)),
                'dog':normalize(avg(Y,5)-avg(Y,42)),'contrast':normalize(diff),
                'abs':normalize(abs(diff)),'curve':normalize(left+right-2*center),
                'mean':normalize(.5*(left+right)),'lr':normalize(np.c_[left,right])}
    @lru_cache(None)
    def channel(r=5,t=12,key='profile',ridge=1.,filtertype='topo'):
        h=stats(t,r)
        if key in h:M=h[key]
        else:
            names={'profile':['ctr','contrast','curve'],'context':['ctr','lr'],'slope':['ctr','contrast'],
                   'invariant':['ctr','abs','curve'],'band':['near','far','dog'],'range':['lr','contrast','mean']}[key]
            M=np.hstack([h[k] for k in names])
        U=normalize(M)
        val,V=np.linalg.eigh(U.T@U)
        top=np.argsort(-val)[:min(32,len(val))]
        lam=ridge*val.sum()/len(top)
        if filtertype=='unit':Z=(U@V[:,top])/np.sqrt(val[top]+lam)
        elif filtertype=='raw':Z=U
        else:Z=(U@V[:,top])*(val[top]/(val[top]+lam))
        return normalize(Z)
    return channel
