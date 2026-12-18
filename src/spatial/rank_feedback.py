"""Scale profile evidence by effective dimension and number of independent cluster contrasts."""
import numpy as np
def profile_weight(X,K):
    S=np.cov(X.T)
    r=np.trace(S)**2/np.sum(S*S)
    levels=np.array([.2,.3,.4])
    raw=.3*(r/4.)*((K-1)/6.)
    return float(levels[np.abs(levels-raw).argmin()]),float(r)
