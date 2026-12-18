"""Next-rate forecasts on receivers disjoint from all transfer endpoints."""
import argparse
import json
from math import log
from pathlib import Path

import numpy as np

from ..unison.round_screen import geometry, law, receive
from . import boundary, counter, read, repeat


def arrival(c, G, m2, flow, d):
    """Return a predictable mask and a gain increment on the recorded load path."""
    impulse = flow@G
    wave = np.zeros_like(impulse)
    remote = np.zeros_like(impulse,dtype=bool)
    for t in range(1,len(flow)):
        touched = c.edges[flow[t-1]!=0].ravel()
        remote[t] = True
        remote[t,touched] = False
        # K is linear in d. Its diagonal term has support only where the
        # impulse does. Use only remote rows of the off-diagonal part.
        middle = (d[t-1]+d[t])/2
        off = boundary.directions(c,G,m2,middle)[0]
        wave[t] = -law.H**2*(off@(d[t-1]*impulse[t-1]))
        wave[t,~remote[t]] = 0
    return impulse,wave,remote


def scores(rate,drive,G,m2,d,c,remote):
    # Current rate observations outside the mask are only used for later predictions.
    selected = []
    def receivers(error,cov):
        mask = remote[len(selected)]
        e = error[mask]
        C = cov[mask][:,mask]
        selected.append(float(-0.5*e@np.linalg.solve(C,e)) if len(e) else 0.)
    full = read.likelihood(rate,drive,G,m2,d,c.edges,action=True,curvature=True,project=receivers)
    # Within each next-rate comparison both covariance terms are the same.
    return np.array([selected,full[:,0]])


def trial(folder):
    meta,tape,_,receipts = read.receive(folder)
    if (0 in meta['final_loads'] and 2 in meta['final_loads']) or tape['rate'][:,:,3].any():
        raise ValueError('unfinished or launched')
    c = geometry.chart(meta['faces'])
    G,m2 = read.matrices(c)
    r = tape['rate'][:,:,1]
    flow = receive.loads(meta,{k:v for k,v in tape.items() if k!='lab'})
    d = counter.replay(c,r)
    drive,wave,remote = arrival(c,G,m2,flow,d)
    values = {b:scores(r,drive+(b-1)*wave,G,m2,d,c,remote) for b in (0,1,-1)}
    vs_stop = values[1]-values[0]
    vs_reverse = values[1]-values[-1]
    info = vs_reverse-2*vs_stop
    if np.min(info,initial=0)<-1.e-7:
        raise ArithmeticError('negative Gaussian contrast information')
    def report(j):
        return dict(vs_stop=vs_stop[j].tolist(),vs_reverse=vs_reverse[j].tolist())
    return dict(key=folder.name,receipts=receipts,writes=len(r),
                remote_counts=remote.sum(axis=1).tolist(),
                exposed_counts=(wave!=0).sum(axis=1).tolist(),
                remote=report(0),full=report(1))


def profile(data):
    A = sum(sum(d['vs_stop']) for d in data)
    B = sum(sum(d['vs_reverse']) for d in data)
    I = B-2*A
    result = dict(unit_minus_cancel=A,unit_minus_reverse=B,information=I)
    if I>1.e-8:
        best = B/(2*I)
        width = np.sqrt((1-best)**2+2*log(20)/I)
        result.update(gain=best, retained=[best-width,best+width])
    return result


def panel(root,bookings):
    rows = [trial(root/f'L{l}-{s}') for l,s in bookings]
    return dict(rows=rows,remote_readings=sum(sum(r['remote_counts']) for r in rows),
                exposed=sum(sum(r['exposed_counts']) for r in rows),
                remote=profile([r['remote'] for r in rows]),
                full=profile([r['full'] for r in rows]))


if __name__=='__main__':
    arg = argparse.ArgumentParser()
    arg.add_argument('root',type=Path,nargs='?',default=repeat.HERE)
    root = arg.parse_args().root
    result = dict(development=panel(root/'records',counter.FRESH),
                  new=panel(root/'repeat',repeat.BOOKINGS))
    print(json.dumps(result,indent=2,allow_nan=False))
