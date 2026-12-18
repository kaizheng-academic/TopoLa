"""Internal EEE alternatives. Posterior updates and criteria never consume annotations."""
from seeds import *
from em_opt import field,pca_graph
from scipy.special import xlogy
def score(X,R,V):
    m=R.sum(0);mu=(R.T@X)/m[:,None]
    S=V-(mu.T@(m[:,None]*mu))/len(X)
    B=np.linalg.solve(S,mu.T)
    L=X@B+np.log(m/len(X))-.5*(mu*B.T).sum(1)
    return logsumexp(L,axis=1).mean()-.5*(X.shape[1]*np.log(2*np.pi)+np.linalg.slogdet(S)[1]+np.trace(np.linalg.solve(S,V)))
def context(n,X):
    A=pca_graph(n)
    W=basegraph(n,'g')
    return dict(A=A,AT=A.T.tocsr(),W=W,WT=W.T.tocsr(),V=X.T@X/len(X))
def calc_em(X,start,G,b=0.,lam=4.,mode='topo',info=0.,ratio=1.,tol=1e-5,steps=500,
            smooth=0.,prior=0.,static=0.,peer=0.,scale=1.,debias=0.,support=0.,reject=0.,mutual=0.,anchorwt=0.,
            bridge=0.,strength=0.,fraction=0.,sharpen=0.,localterm=0.,steer=0.,retain=1.,
            channel=0.,reg=.2,ball=0.,delay=0.,barrier=0.):
    A=G['A'];AT=G['AT'];W=G['W'];WT=G['WT'];V=G['V']
    N,D=X.shape;K=start.shape[1]
    R=start.copy();prev=None;worst=np.inf
    if smooth:
        Y=(1-smooth)*X+smooth*G['S']
        V2=retain*((1-smooth)*V+smooth*G['V2'])+(1-retain)*(Y.T@Y/N)
    else:Y=X;V2=V
    if prior or static:
        fixed=prior*G['guide']+static*G['anchor']
    else:fixed=0.
    for it in range(1,steps+1):
        mass=R.sum(0)
        if mass.min()<1.e-9:raise ValueError('vanished component')
        mu=(R.T@Y)/mass[:,None]
        cov=V2-(mu.T@(mass[:,None]*mu))/N
        cov=.5*(cov+cov.T)*scale
        T=np.linalg.solve(cov,mu.T)
        L=Y@T+np.log(mass/N)-.5*(mu*T.T).sum(1)+fixed
        val=-.5*N*(D*np.log(2*np.pi)+np.linalg.slogdet(cov)[1]+np.trace(np.linalg.solve(cov,V2)))
        if channel:
            U=G['profiles'];T0=G['gram']
            B=(R.T@U)/mass[:,None]
            S=T0-(B.T@(mass[:,None]*B))/N+reg*np.eye(U.shape[1])/U.shape[1]
            C=np.linalg.solve(S,B.T)
            L+=channel*(U@C-.5*(B*C.T).sum(1))
            val-=.5*channel*N*(np.linalg.slogdet(S)[1]+U.shape[1])
        adj=0.;pen=0.
        if ball:
            Zaux=G['profiles'];T0=G['gram']
            C=R.T@Zaux/mass[:,None]
            Dtot=max(np.trace(T0)-np.sum(C**2*mass[:,None])/N+reg,1e-6)
            a0=ball/Dtot
            L+=a0*(Zaux@C.T-.5*np.sum(C*C,axis=1))
            val-=.5*ball*N*(np.log(Dtot)+(np.trace(T0)+reg)/Dtot)
        if barrier:
            avg=AT@R
            strengths=(avg*avg).sum(0)
            rate=1.e-2*N/K
            adj=adj+barrier*N/K*(A@(avg/(strengths+rate)))
            pen+=.5*barrier*N/K*np.log(strengths+rate).sum()
        if b:
            U=AT@R
            v,f=field(U,N/K*lam,mode)
            adj=b*(A@v)
            pen+=b*f
        if info:
            Q=W@R
            q=(Q+1.e-6/K)/(1.+1.e-6)
            lp=np.log(q)-ratio*np.log(q.mean(0))
            adj=adj+info*(WT@lp)
            pen+=info*(1.+1.e-6)*np.sum(q*lp)
        if mutual:
            # Joint distribution of two independent draws from a spot's neighborhood.
            F=W@R
            Q=(F.T@F/N+1.e-6/K**2)/(1.+1.e-6)
            probs=Q.sum(1);ln=np.log(probs)
            e=-ln@probs
            mi=2*e+(Q*np.log(Q)).sum()
            grad=np.log(Q)-(1.-.5*mi/e)*(ln[:,None]+ln[None,:])
            adj=adj+(2.*mutual/(e*(1.+1.e-6)))*(WT@F@grad)
            pen+=mutual*N*mi/e
        if support:
            U=AT@R
            Lm=mass/N*K
            g=np.sqrt(1/(Lm+.3))
            v,f=field(U*g,N/K*lam,mode)
            adj=adj+support*(A@(v*g)-.5*K/N*np.sum(v*U,axis=0)*g**3)
            pen+=support*f
        if peer:
            # cross-view convex mutual information. Each fixed view has its own cluster numbering.
            F=G['stack'];Q=F.T@R+1.e-5
            lp=np.log(Q)-np.log(Q.reshape(-1,K,K).sum(1,keepdims=True).repeat(K,axis=1).reshape(-1,K))
            adj=adj+peer*(F@lp)/G['nviews']
            pen+=peer*np.sum(Q*lp)/G['nviews']
        if anchorwt:
            v=G['basis'];z=anchorwt*(v@(G['kernel']@(v.T@R)))
            adj=adj+z;pen+=.5*np.sum(z*R)
        if bridge:
            F=G['embedding']
            B=F@(F.T@R)
            q=np.sum(R*B,0)
            denom=(1-fraction)+fraction*(mass*K/N)
            adj=adj+bridge*(B/denom-(.5*fraction*K/N)*q/denom**2)
            pen+=bridge*.5*np.sum(q/denom)
        if strength:
            F=G['embedding']
            U=F.T@R;B,f=field(U,N/K*lam,mode)
            adj=adj+strength*(F@B);pen+=strength*f
        if localterm:
            F=G['embedding'];Z=(F.T@R)
            Q=Z.T@Z;delta=1.e-5*N/K
            adj=adj+localterm*(F@Z@np.linalg.inv(Q+np.eye(K)*delta))*N/K
            pen+=localterm*.5*N/K*np.linalg.slogdet(Q+np.eye(K)*delta)[1]
        if sharpen:
            adj=adj+sharpen*R
            pen+=sharpen*.5*(R*R).sum()
        if debias:
            lp=np.log(mass/N*K)
            adj=adj-debias*lp
            pen-=debias*np.sum(mass*lp)
        if reject:
            A1=G['Qprior'];adj=adj+reject*A1;pen+=reject*np.sum(A1*R)
        L+=adj
        z=logsumexp(L,axis=1)
        val+=z.sum()+pen-np.sum(adj*R)
        R=np.exp(L-z[:,None])
        if prev is not None:
            worst=min(worst,val-prev)
            if abs(val-prev)<tol*abs(val):break
        prev=val
    ll=score(X,R,V)
    assert np.isfinite(ll)
    return R,dict(ll=ll,steps=it,conv=int(it<steps),jump=worst)
