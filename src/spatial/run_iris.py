from profiles_i import *
from diffusion import graphid
again=list(range(6001,6076))
def settings():
    target=dict(graph=graphid('mid'),weight=.28,pair=.005,profile=dict(key='context',r=5),amount=.05)
    return dict(base={},prior=previous,method=target,alternative=dict(target,graph=graphid('edge')),simple=dict(graph=graphid('mid'),weight=.2,pair=.005),
                no_context=dict(graph=graphid('mid'),weight=.28,pair=.005),
                no_filter=dict(target,profile=dict(key='context',r=5,filtertype='raw'),op='raw'))
