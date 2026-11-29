"""Finite cube resolvent with bounded log-time quadrature and images/sine heat kernels."""
from functools import lru_cache
import math
import numpy as np
from scipy.special import ive


def heat(boundary,r,t):
    if t<min(1e7,boundary**2/256):
        def p(order):
            order=np.asarray(order)
            # The terminal images many diffusion lengths away can be negligible.
            return ive(abs(order),2*t)
        k0=k1=k2=0.
        for winding in (-1,0,1):
            off=4*boundary*winding
            anchor=p(off)
            k0+=anchor-p(2*boundary+off)
            k1+=p(r+off)-p(2*boundary+r+off)
            k2+=anchor-p(2*boundary+2*r+off)
        a=min(1.,boundary/(8*t))
        # min omitted separation >= 4B, increasing by 4B for each image.
        er=4*math.exp(-4*boundary*a+4*t*math.sinh(a/2)**2)/(-math.expm1(-4*boundary*a))
    else:
        limit=min(2*boundary-1,math.ceil(boundary*math.sqrt(140/t)))
        k=np.arange(1,limit+1)
        phi=np.pi*k/(2*boundary)
        weight=np.exp(-4*t*np.sin(phi/2)**2)/boundary
        odd=weight[::2]
        k0=odd.sum()
        argument=phi[:,None]*r
        k1=odd@np.cos(argument[::2])
        weight[::2]*=-1
        k2=(np.sum(abs(weight))-weight@np.cos(2*argument))/2
        er=2*math.exp(-140)
    return k0,k1,k2,er


@lru_cache(maxsize=6)
def axis_heat(boundary,maximum,dimension=3):
    """Sine spectrum ≥ d/B². Each operator resolvent entry has the stated errors."""
    if not 0 < maximum < boundary:raise ValueError("receiver outside source guide")
    step=.08
    slack=dimension/boundary**2
    lo=math.floor(math.log(1e-15)/step)
    hi=math.ceil(math.log(110/slack)/step)
    a=math.pi/4
    tail=math.exp(-2*math.pi*a/step)
    error=2*tail/((1-tail)*slack*math.cos(a))
    error+=step*math.exp(step*lo)/math.expm1(step)
    xmax=math.exp(step*hi)
    error+=math.exp(-slack*xmax)/slack
    r=np.arange(1,maximum+1)
    visits=np.zeros(maximum)
    diagonal=np.zeros(maximum)
    for k in range(lo,hi+1):
        t=math.exp(step*k)
        k0,k1,k2,eps=heat(boundary,r,t)
        coeff=step*t*k0**(dimension-1)
        visits+=coeff*k1
        diagonal+=coeff*k2
        error+=step*t*dimension*eps*(1+eps)**(dimension-1)
    d=1/12
    visits/=d
    diagonal/=d
    if not np.all((visits>0)&(diagonal>1)):raise ValueError("invalid finite occupation")
    return visits/diagonal,1/diagonal,visits,error/d
