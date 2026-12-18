from local_profiles import *
from diffusion import graphid
def view(n,d,channel,cfg):
    opts=cfg.copy(); geom=opts.pop('geometry',None)
    params=opts.pop('profile',None)
    if geom:
        U=channel['spatial'][geom]
        ctx=contexts(n,d['g'],U,'both',[opts])
    else:ctx=context(n,d['g'])
    if params:
        U=channel['ch'](**params)
        if 'second' in opts:
            U=normalize(np.column_stack([U,channel['ch'](**opts.pop('second'))]))
        if opts.pop('effective',False):
            from rank_feedback import profile_weight
            opts['channel']=profile_weight(d['g'],int(d['K']))[0]
        if 'kpower' in opts:
            opts['channel'] *= (int(d['K'])/6.)**opts.pop('kpower')
        ctx['embedding']=U*np.sqrt(int(d['K'])/len(U))
        ctx['profiles']=U;ctx['gram']=U.T@U/len(U)
    return ctx,opts
def channels(d,grid):
    X=d['g'];xy=d['gxy']
    ch=patches(X,xy);fac,_=operator(xy,X)
    spatial={k:sparse_support(fac(**graph_options(graphid(k))),75) for k in set(v.get('geometry') for v in grid.values()) if k}
    return dict(ch=ch,spatial=spatial)
def fit_one(d,starts,ctx,params,check):
    X=d['g'];nn=d['gnn'];K=int(d['K'])
    gram(ctx,starts)
    results=[]
    for a in starts:
        opts=params.copy();R=a[opts.pop('start','post')]
        v,info=calc_em(X,R,ctx,**opts)
        if check:assert np.allclose(v,a['post'],atol=1e-7)
        raw=v.argmax(1);y=vote(raw,nn,K)
        results.append((raw,y,info))
    return results
