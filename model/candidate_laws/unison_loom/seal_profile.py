"""Bound a delivery phase slope with an unknown active phase and unknown seal offsets."""
import json

import numpy as np

from . import seal_clock as sc

TAU = 2*np.pi
LOG20 = np.log(20.)
# Positive padding per observation for floating point evaluation of the envelope.
PAD = 2.e-10


def surface(d, ages, centres, step, grid, widen):
    """Upper log likelihood on (active turn, phase) cells, sorted by phase."""
    a = np.where(d['plus'], d['offset'], 1-d['offset'])
    c = np.where(d['plus'], d['cross'], -d['cross'])
    r = abs(ages)*step/2 + np.pi/grid*widen
    bias = abs(c)*r**2/2+PAD
    # For a shift h the probability is at most p+Re(-i*c)*h+bias.
    # Tangent to log at p+bias, then maximize the two linear terms.
    angles = TAU*np.arange(grid)/grid
    co, si = np.cos(angles)[None,:,None], np.sin(angles)[None,:,None]
    out = np.empty((len(centres), grid))
    chunk = max(1, 350000//(grid*len(ages)))
    for j in range(0,len(centres),chunk):
        idx = slice(j,j+chunk)
        z = c*np.exp(-1j*centres[idx,None,None]*ages)
        p = a+bias+z.real*co+z.imag*si
        if p.min()<=0:
            raise ValueError('invalid tangent')
        deriv = (z.imag*co-z.real*si)/p
        out[idx] = (np.log(p).sum(2)+step/2*abs(deriv@ages.astype(float))
                    +widen*np.pi/grid*abs(deriv.sum(2)))
    return out


def preliminary(groups, ref, n=2048, grid=32):
    # First let every delay in every history have its own free phase.
    step = TAU/n
    x = np.arange(n)*step
    scores = np.zeros(n)
    for d in groups:
        for count in [22,23,24]:
            g = d[d['delay']==count]
            age = g['age']-int(np.median(g['age']))
            scores += surface(g,age,x,step,grid,1).max(axis=1)
    return np.flatnonzero(scores>=ref-LOG20), step, scores


def intervals(idx,n):
    if not len(idx):
        return []
    ids = np.sort(np.append(idx,n) if 0 in idx else idx)
    return [[float(max(0,k[0]-.5)*TAU/n),float(min(n,k[-1]+.5)*TAU/n)]
            for k in np.split(ids,np.flatnonzero(np.diff(ids)>1)+1)]


def joint(groups, ids, step, grid):
    # Phase at 23 is free per settlement. Each member uses its own
    # active age before that phase. The slope is common to all groups.
    x = ids*step
    joint = np.zeros((len(x),grid))
    p = np.arange(grid)[None,:]
    b = p.T
    plus, minus = (p+b)%grid, (p-b)%grid
    for d in groups:
        mats = []
        for delay in [22,23,24]:
            g = d[d['delay']==delay]
            mats.append(surface(g,g['age'],x,step,grid,1+abs(delay-23)))
        for j,(l,m,r) in enumerate(zip(*mats,strict=True)):
            joint[j] += np.max(l[minus]+m+r[plus],axis=1)
    return joint


def bound(groups, coarse=2048, subdiv=16, grid=512):
    ref = float(sum(sc.likelihood(d,(d['age']+d['delay'])*sc.THETA) for d in groups))
    ok,step,scores = preliminary(groups,ref,coarse)
    ids = (subdiv*ok[:,None]+np.arange(subdiv)-(subdiv-1)/2).ravel()
    vals = joint(groups,ids,step/subdiv,grid)
    gain = ref-vals
    envelope = gain.min(axis=0)
    # Allow one full active turn and one delivery turn, keeping periodic endpoints.
    keep = gain<=LOG20
    left = (ids-.5)*step/subdiv
    right = (ids+.5)*step/subdiv
    if left.min()<0 or right.max()>TAU or not keep.any():
        raise ValueError('inspect active branch')
    a = np.flatnonzero(keep.any(axis=1))
    ratios = (np.maximum(0,np.arange(grid)-.5)*TAU/grid)[None,:]/right[:,None]
    fail = scores[scores<ref-LOG20]
    return dict(reference=ref, coarse=intervals(ok,coarse),
                first_gap=ref-float(fail.max()), tested=len(ids),
                active=[float(left[a[0]]),float(right[a[-1]])],
                delivery=intervals(np.flatnonzero(keep.any(axis=0)),grid),
                ratio_min=float(ratios[keep].min()),
                zero_fine=float(envelope[0]),
                half_fine=float(gain[ratios<=.5].min()),
                fifth_fine=float(gain[ratios<=.2].min()),grid=grid,
                profile=np.round(envelope,7).tolist())


def collect():
    groups = [sc.read(k) for k in sc.KEYS[4:]]
    return dict(all=bound(groups), quiet=bound([d[d['age']>0] for d in groups]))


if __name__=='__main__':
    print(json.dumps(collect(),indent=2,allow_nan=False))
