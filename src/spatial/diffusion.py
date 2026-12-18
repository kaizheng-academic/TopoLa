from topology import *
from scipy.sparse.linalg import eigsh
def heat_basis(W,steps,rank=48):
    G=.5*(W+W.T)
    z=diags(1/np.sqrt(G.sum(1).A1))
    M=z@G@z
    ev,F=eigsh(M,k=rank,which='LA',tol=1e-7,v0=np.random.default_rng(51).normal(size=M.shape[0]))
    ev=ev.clip(0.,1.)
    return F*(ev**steps)
def graphid(tag):
    m={'short':'a_6_1_5_0_16_raw','long':'a_12_1_9_0_48_raw','mid':'a_8_2_8_5_32_root',
       'thin':'a_20_0.6_7_0_90_unit','edge':'a_6_1_5_5_16_raw','iso':'iso'}
    return m[tag]
def region_basis(d,mode,fac):
    _,kind,steps=mode.split('_')
    tag=graphid(kind)
    W=sparse_support(fac(**graph_options(tag)),85)
    V=heat_basis(W,int(steps),rank=48)
    return W,V
