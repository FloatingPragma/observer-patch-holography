"""Outer growth bounds with a common launch normalization and fixed edge speeds."""
import json
import numpy as np
from . import appointment_flight as flight
from .appointment_clock import TAU, NOMINAL, PAD, THRESHOLD, KEYS, travel


def sample():
    data,arr = [],[]
    for key in KEYS:
        d,paths,lam = flight.paths(key)
        data.append(d)
        arr.extend(paths)
    d = np.concatenate(data)
    row = np.repeat(np.arange(len(d)),list(map(len,arr)))
    t = np.array([u for a in arr for u in a])
    if t.min()<0 or t.max()>60 or lam>.013:
        raise ValueError('outside derivative bounds')
    q = travel.cf.plus(d,NOMINAL*d['age'])
    ref = np.log(np.where(d['plus'],q,1-q)).sum()
    s = np.where(d['plus'],1,-1)
    return (float(ref),row,t,lam,TAU*np.bincount(row,minlength=len(d)),
            np.where(d['plus'],d['offset'],1-d['offset']),
            s*d['cross']*np.exp(-1j*NOMINAL*d['age']))


def box(data,h,c,dh,dc):
    if abs(h)+dh>.0010000001 or c+dc>1.30000001 or c-dc<.24999999:
        raise ValueError('outside box')
    ref,row,t,lam,k,a,z = data
    def total(q):
        return TAU*np.bincount(row,q,minlength=len(a))
    e = np.exp(h*t)
    x = c*e
    y = lam*h*x
    turn = total(-np.log1p(-y)/(lam*h) if h else x)
    word = z*np.exp(1j*turn)
    p = a+word.real
    gain = float(ref-np.log(p).sum())
    dc_angle = total(e/(1-y))
    dh_angle = total(t*x/(1-y)+lam*x*x*(.5+y*(2/3+.75*y)))
    delta = k*(1.08*dc+85*dh)
    rem = k*(.0001*dc**2+136*dc*dh+5400*dh**2)/2
    upper = p+abs(z)*(delta**2/2+rem)+PAD
    slope = word.imag/upper
    low = ref-np.log(upper).sum()-dc*abs(slope@dc_angle)-dh*abs(slope@dh_angle)
    return float(low),gain


def search(data,sign):
    # The projection is a hull. Stop refining intervals already inside it.
    edge = best = 0.
    worst = np.inf
    visited = 0
    candidate = None
    todo = [(0.0005*sign,.775,.0005,.525)]
    while todo:
        h,c,dh,dc = todo.pop()
        if sign*h+dh<=edge:
            continue
        low,gain = box(data,h,c,dh,dc)
        visited += 1
        if low>THRESHOLD:
            worst = min(worst,low)
            continue
        if gain<=THRESHOLD and sign*h>best:
            best = sign*h
            candidate = [h,c,gain]
            edge = max(edge,best)
        if dh<.000001 and dc<.00005:
            edge = max(edge,sign*h+dh)
        elif dc>45*dh:
            todo.extend([(h,c+u*dc/2,dh,dc/2) for u in [-1,1]])
        else:
            todo.extend([(h+u*sign*dh/2,c,dh/2,dc) for u in [-1,1]])
    return dict(limit=sign*edge,inside=candidate,min_exclusion=worst,cells=visited)


def collect():
    data = sample()
    return dict(negative=search(data,-1),positive=search(data,1))


if __name__=='__main__':
    print(json.dumps(collect(),indent=2,allow_nan=False))
