from refine import *
def entropy(a):
    v=a/a.sum()
    return -np.sum(xlogy(v,v))
def nmut(a):
    x=entropy(a.sum(0));y=entropy(a.sum(1))
    return 2*(x+y-entropy(a))/(x+y+1e-14)
