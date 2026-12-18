"""A fixed-K transfer of a block of spots at a local Hartigan-Wong optimum.
The proposal uses projected TopoLa costs. No labels are used for generating or accepting moves.
"""
from scan import *
from iris import centers
from itertools import combinations
class Trial:
    def __init__(self,n,options):
        self.n=n;d=dataset(n);self.K=int(d['K'])
        self.X=X=d['i'];self.N=len(X);self.s=X.var(0).sum()
        self.T=np.load(inputs/f'kernel_i{n}.npy',mmap_mode='r')
        self.B=available(n,'topo')
        fac,_=operator(d['ixy'],X)
        self.profile=patches(X,d['ixy'])
        self.geom=geometry_ir(n,X,fac,options['graph'],'tl')
        self.configure(options)
    def configure(self,options):
        opt=options.copy();assert opt.pop('graph')==prior['graph']
        opt['profile']=self.profile(**opt['profile'])
        self.opt=opt
        self.U=opt['profile']*np.sqrt(self.s*opt['amount'])
        self.Y=self.X+opt['weight']*self.geom[0]
        self.lam=opt.get('ridge',4.)*self.N*self.s/self.X.shape[1]
        self.V=self.X.T@self.X
    def solve(self,C,y=None,check=False):
        z,h=fit(self.X,C,self.geom,self.B,initial_memberships=y,check=check,**self.opt)
        if not h['converged']:raise ArithmeticError((self.n,h))
        return z,h
    def costs(self,y,gram=None):
        h=np.eye(self.K)[y]
        if gram is None:gram=h.T@(self.T@h)
        m=h.sum(0)
        S=self.V-(self.Y.T@h/m)@(h.T@self.Y)
        D=self.U-h@(h.T@self.U/m[:,None])
        value=self.lam*np.linalg.slogdet(np.eye(len(S))+S/self.lam)[1]+(D**2).sum()
        return dict(cost=value/(self.s*self.N),topo=gram.trace()/self.N,small=m.min()/len(y),large=m.max()/len(y))
    def project(self,y):
        H=np.eye(self.K)[y]
        S=self.V-(self.Y.T@H/H.sum(0))@(H.T@self.Y)
        Q=np.linalg.cholesky(self.lam*np.linalg.inv(S+self.lam*np.eye(len(S))))
        return np.c_[self.Y@Q,self.U]
    def proposals(self,y,mode='joint'):
        H=np.eye(self.K)[y];m=H.sum(0)
        G=H.T@(self.T@H)
        Z=self.project(y)
        C=H.T@Z/m[:,None]
        pairs=[]
        for a,b in combinations(range(self.K),2):
            ward=((C[a]-C[b])**2).sum()/(1/m[a]+1/m[b])/(self.N*self.s)
            adj=2*G[a,b]/self.N
            if adj>0:pairs.append((a,b,ward,adj))
        cuts={}
        for i in range(self.K):
            idx=np.flatnonzero(y==i)
            if len(idx)<24:continue
            X=Z[idx]-C[i]
            # Maximum 1D between-cluster scatter along the leading residual eigenvector.
            u=np.linalg.eigh(X.T@X)[1][:,-1]
            proj=X@u
            order=np.argsort(proj)
            L=len(idx)
            sizes=np.arange(1,L)
            energy=np.cumsum(proj[order])[:-1]**2*L/(sizes*(L-sizes))
            energy[(sizes<.10*L)|(sizes>.90*L)]=-np.inf
            t=energy.argmax()+1
            left=idx[order[:t]]
            gain=np.sum(X[order[:t]].sum(0)**2)*L/(t*(L-t))/(self.N*self.s)
            cuts[i]=(gain,left)
        rank=[]
        for a,b,w,adj in pairs:
            for i,(gain,left) in cuts.items():
                if i==a or i==b:continue
                rank.append(dict(a=a,b=b,i=i,ward=w,adj=adj,gain=gain,excess=w-gain,ratio=adj/(w+1.e-10)))
        rank.sort(key=lambda q: -q['adj'])
        for j,c in enumerate(rank):
            a,b,i=c['a'],c['b'],c['i']
            z=y.copy();z[y==b]=a;z[cuts[i][1]]=b
            yield c,z
    def moves(self,y):
        cand=list(self.proposals(y))
        def ordered(k):return sorted(cand,key=lambda q:k(q[0]))
        choices={}
        for label,criteria in [('gain',lambda x:x['excess']),('edge',lambda x:(-x['adj'],-x['gain'])),('ratio',lambda x:(-x['ratio'],-x['gain'])),('mix',lambda x:x['excess']-2*x['adj']),('mass',lambda x:(-x['gain'],-x['adj']))]:
            for k,(q,u) in enumerate(ordered(criteria)[:2]):
                token=tuple(q[t] for t in ('a','b','i'))
                if token not in choices:choices[token]=(q,u,[])
                choices[token][2].append(label+str(k))
        return choices.values()
