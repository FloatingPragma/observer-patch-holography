"""Separate check at the rate times. Propagate one mean derivative and joint covariance."""
import json
from pathlib import Path

import numpy as np

from ..chime import memory
from ..unison.round_screen import geometry, receive
from . import counter, read

HERE = Path(__file__).parent


def work(folder):
    log, tape, _, receipts = read.receive(folder)
    c = geometry.chart(log['faces'])
    rate = tape['rate'][:,:,1]
    T,q = rate.shape
    flow = receive.loads(log,{k:v for k,v in tape.items() if k!='lab'})
    I = np.eye(q)
    h = s = 1/3
    B = np.sqrt(c.weight)[:,None]*memory.differences(I,c.edges,c.area).T
    L = B.T@B
    pin = 1.5/(4*c.radius**2)
    Q = (s/4)*(L+pin*I)
    scales = []
    count = np.zeros(q,dtype=int)
    for r in rate:
        scales.append(1-count/(2*counter.capacity(c)))
        count = counter.step(c,count,(r*r>=6).astype(int))
    def half(d):
        a,b = c.edges.T
        weight = c.weight*(d[a]-d[b])
        V = memory.divergence(weight,c.edges,c.area)/np.sqrt(c.area)/4
        return h/2*(B.T@(B*((d[a]+d[b])/2)[:,None])+np.diag(pin*d+V))
    if not T:
        return receipts,np.empty((0,4))
    F = half(scales[0])
    V = 1.5*np.block([[I,-F],[-F,I+F@F]])
    V[q:,q:] += Q
    y = np.zeros((2*q,2))  # conditional mean at 1 and its derivative
    y[q:,0] = flow[0]@B
    out = []
    active = np.zeros(q,dtype=bool)
    for t in range(T):
        W = V[q:,q:]+I/(2*s)
        residual = rate[t]-y[q:,0]
        slope = y[q:,1]
        def gain(keep):
            if not keep.any():
                return 0.,0.
            u = slope[keep]
            a = np.linalg.solve(W[keep][:,keep],u)
            return float(a@(residual[keep]+u/2)), float(2*a@(residual[keep]+u))
        out.append((*gain(active),*gain(np.ones(q,dtype=bool))))
        if t+1==T:
            break
        K = np.linalg.solve(W,V[q:]).T
        y += K@np.column_stack((residual,-slope))
        V -= K@V[q:]
        M = half(scales[t])+half(scales[t+1])
        D = np.diag(h*scales[t])
        A = np.block([[I,D],[-M,I-M@D]])
        V = A@V@A.T + (s/2)*np.block([[I,-M],[-M,M@M]])
        V[q:,q:] += 2*Q
        V = (V+V.T)/2
        y = A@y
        y[q:,0] += flow[t+1]@B
        # Sum at each untouched listener over its incident edges.
        active[:] = True
        for i,j in c.edges[flow[t]!=0]:
            active[i] = active[j] = False
        delta = D@(B.T@flow[t])
        d = (scales[t]+scales[t+1])/2
        for (i,j),w in zip(c.edges,c.weight):
            response = h*w*(d[i]+d[j])/(2*np.sqrt(c.area[i]*c.area[j]))
            if active[i]:
                y[q+i,1] += response*delta[j]
            if active[j]:
                y[q+j,1] += response*delta[i]
    return receipts,np.array(out)


def verify():
    reference = json.loads((HERE/'arrival.json').read_text())
    output = {}
    for name,folder in [('development','records'),('new','repeat')]:
        for row in reference[name]['rows']:
            receipts,fresh = work(HERE/folder/row['key'])
            if receipts != row['receipts']:
                raise ValueError('different receipts')
            original = np.column_stack([row[k][t] for k in ['remote','full']
                                        for t in ['vs_stop','vs_reverse']])
            np.testing.assert_allclose(fresh,original,rtol=1.e-9,atol=1.e-9)
            output[row['key']] = dict(writes=len(fresh),max_error=float(np.max(
                abs(fresh-original),initial=0.)),totals=fresh.sum(axis=0).tolist())
    return output


if __name__=='__main__':
    print(json.dumps(verify(),indent=2,allow_nan=False))
