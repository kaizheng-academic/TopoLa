from base import *

from kernel import basegraph
from scipy.special import logsumexp, softmax
from scipy.sparse import diags
from scipy.sparse.linalg import splu
import time,traceback
old=root

def dataset(n,rep=0):
    d=get(inputs/f'{n}.npz')
    if rep:
        f=inputs/f'rep_{rep}_{n}.npy'
        d['g']=np.load(f)
    return d
