"""Two clock charts with local buffering. The immediate reflections are forecasts only."""
import json

import numpy as np
from scipy.spatial.distance import pdist

from . import moment_map, reader, seal_clock as sc

R = .01
FAST = .001


def flight(h,t,d):
    # Time to cover comoving length d from the send time t at light speed.
    return -np.log1p(-h*d*np.exp(h*t))/h if h else np.broadcast_arrays(d,t)[0]


def check(key):
    info,*_,delay,_ = sc.delivered(key)
    mesh = reader.layout(info)
    T,K = info['passes'],len(mesh.visits)
    a,b = mesh.pair.T
    slots = np.empty(len(a),int)
    for j,edges in enumerate(mesh.visits):
        slots[edges] = j
    starts = (slots+.25)/K
    ends = (slots+.75)/K
    by_home = np.empty((mesh.n,3))
    for i in [0,1]:
        by_home[mesh.pair[:,i],mesh.slot[:,i]] = starts
    assert (np.diff(by_home,axis=1)>1/(2*K)).all()
    xyz = moment_map.bearings(info)
    xyz[0] = 0
    # Keep the test baseline from 0 to 16 unchanged in the line control.
    line = np.linspace(0,1,mesh.n)[:,None]
    line[[16,-1]] = line[[-1,16]]
    bounds = []
    for pos in [line*R,xyz*R]:
        assert np.min(pdist(pos))>0
        # Every observer can translate by its own position without changing ranges.
        assert np.linalg.matrix_rank(pos-pos.mean(axis=0))==pos.shape[1]
        dist = np.linalg.norm(pos[a]-pos[b],axis=1)
        base = float(np.linalg.norm(pos[0]-pos[16]))
        for h in [0.,FAST]:
            start = np.arange(T)[:,None]+starts
            slack = ends-starts-flight(h,start,dist)
            # For the last flood check *all* edges even after a receiver has sealed.
            # A message sent on the preceding tick may wait until the next read.
            times = T+np.arange(int(delay.max()))[:,None]
            left = 1-flight(h,times,dist)
            if min(slack.min(),left.min())<=0:
                raise ValueError('missed appointment')
            echo = [float(flight(h,t,2*base)) for t in [0,T]]
            bounds.append(dict(dimension=pos.shape[1], h=h,
                        active=float(slack.min()),delivery=float(left.min()),
                        hypothetical_echo=echo, ratio=echo[1]/echo[0]))
    return dict(writes=T, stages=K, seal=int(T+delay.max()),
                edges=len(a), charts=bounds)


def collect():
    return dict(radius=R, records={k:check(k) for k in sc.KEYS[4:]})


if __name__=='__main__':
    print(json.dumps(collect(),indent=2,allow_nan=False))
