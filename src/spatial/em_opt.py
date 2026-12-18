"""Regularized EEE using the original HC initialization and the unaltered data matrix."""
from common import *
def pca_graph(n,angle='spatial'):
    A=basegraph(n,'g')
    rho=float(get(inputs/f'graph_g{n}.npz')['rho'])
    return A/np.sqrt(rho)

def field(U,ridge,mode='topo'):
    g=U.T@U
    if mode=='plain':
        v=U;phi=.5*np.trace(g)
    elif mode=='diag':
        d=np.diag(g);v=U*(d/(ridge+d))
        phi=.5*np.sum(d-ridge*np.log1p(d/ridge))
    elif mode=='topo':
        B=g+ridge*np.eye(g.shape[1])
        v=U@np.linalg.solve(B,g)
        phi=.5*(np.trace(g)-ridge*np.linalg.slogdet(B/ridge)[1])
    else:raise KeyError(mode)
    return v,phi
