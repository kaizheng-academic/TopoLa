"""Deterministic fixed-K block transfer inside TopoLa-weighted Hartigan-Wong."""
from moves import *
from time import perf_counter
def new_config():
    return dict(prior,profile=dict(key='context',r=4),weight=.20,amount=.175,ridge=7.)
def support(T,h,K):
    H=np.eye(K)[h]
    return np.sum(H*(T@H))/len(h)
class Block(Trial):
    def __init__(self,n,cfg):
        super().__init__(n,cfg)
        self.cache={}; self.profiles={}
    def score(self,h):
        key=h.tobytes()
        if key not in self.profiles:
            q=support(self.T,h,self.K)
            d=self.U-centers(self.U,h,self.K)[h]
            sc=np.sum(d*d)/np.sum(self.U*self.U)
            self.profiles[key]=(q,sc,(1.-q)*sc)
        return self.profiles[key]
    def evaluate(self,C,y,check=False,exhaustive=False):
        # Restrict the search to the strongest inter-cluster TopoLa connection and
        # the least expensive adjacent merge in the current transfer metric.
        options=list(self.proposals(y))
        first=max(options,key=lambda p:p[0]['adj'])[0]
        cheap=min(options,key=lambda p:p[0]['ward'])[0]
        candidates=[(y,self.score(y),None)]
        err=0.;calls=0
        for meta,u in options:
            tag=(meta['a'],meta['b'])
            if not exhaustive and not any(tag==(c['a'],c['b']) for c in (first,cheap)):continue
            k=u.tobytes()
            if k in self.cache:z,diag=self.cache[k]
            else:
                z,diag=self.solve(C,u,check)
                self.cache[k]=z,diag
            calls+=1
            err=max(err,diag['error'])
            candidates.append((z,self.score(z),meta))
        return candidates,err,calls
def select(candidates,exponent=1.):
    # Retain initial solution on a numerical tie.
    score=lambda a:(1.-a[1][0])*a[1][1]**exponent
    keep=candidates[0]
    for c in candidates[1:]:
        if score(c)<score(keep)-1e-12:keep=c
    return keep
def inference(n,ss,config=None,check=False,controls=False,starts=None):
    obj=Block(n,config or new_config());X=obj.X
    original=prior.copy();original.pop('graph');original['profile']=obj.profile(**original['profile'])
    if starts is None:raise ValueError('Provide the matched initial centers')
    rows=[];lab={};memo={}
    for ind,(s,st) in enumerate(zip(ss,starts)):
        C=st['C']
        if C.tobytes() not in memo:
            start,diag=obj.solve(C,check=check)
            cand,err,m=obj.evaluate(C,start,check)
            keep=select(cand)
            chosen={'update':keep,'local':cand[0]}
            if controls:
                chosen['only_support']=select(cand,0)
                chosen['half']=select(cand,.5)
            memo[C.tobytes()]=chosen,diag,max(err,diag['error']),m
        chosen,diag,err,m=memo[C.tobytes()]
        for k,(y,(supp,var,j),meta) in chosen.items():
            lab[f'{k}_{s}']=y.astype(np.int8)
            rows.append(dict(slice=n,seed=s,batch=ind//5,key=k,topo=supp,variance=var,criterion=j,
                             accepted=int(meta is not None),tried=0 if k=='local' else m,error=err,
                             merge_a=meta['a'] if meta else -1,merge_b=meta['b'] if meta else -1,split=meta['i'] if meta else -1))
    return rows,lab
