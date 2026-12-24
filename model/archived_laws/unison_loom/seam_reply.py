"""Independent first-response computation from the delivered ring paths and seam receipts."""
import json
import numpy as np

from ..chime import ports
from . import connection as cn
from .latency import packet
from .first_reply import panels, settings
from .reader import layout
from .law import HERE, BOOKINGS


def first(key):
    info,r,_,j,o,c,z,B = packet(key)
    mesh = cn.Mesh(info)
    view = layout(info)
    x = np.sqrt(cn.S)*(r['lo'][0]-r['hi'][0])/2
    target,remote,even = settings(info,view,x)
    copies,truth = panels(x,remote & even,'sign')
    if not np.array_equal(copies[truth],x):
        raise ValueError('setting lost')
    edges = np.flatnonzero(~remote)
    if np.any(np.sum(B[edges][:,target]!=0,axis=1)!=1):
        raise ValueError('overlapping targets')
    close,reply = [],[]
    for angles in copies:
        a = np.expm1(1j*angles)[:,None,None]
        U = np.eye(5)+a*ports.P[view.port]+a.conj()*ports.Q[view.port]
        z1,G = mesh.evaluate(U)
        nxt,em = mesh.step(U,np.zeros_like(U),j[0],G)
        resp = cn.central(em)
        measured = cn.channels(z1)
        check = j[0]-cn.H*(B@((2*measured[:,1]-3*measured[:,3])/5))
        if not np.allclose(resp,check,rtol=0.,atol=1.e-11):
            raise ValueError('inconsistent detector convention')
        close.append(resp[edges])
        reply.append(cn.channels(mesh.loops(nxt)[target]))
    def scores(y,m):
        q = -cn.S/2*np.sum((np.asarray(m).reshape(32,-1)-y.ravel())**2,axis=1)
        return q-q[0]
    a = scores(c[0,edges],close)
    b = scores(o[1,edges],close)
    d = scores(r['rate'][1,target],reply)
    return dict(truth=truth,edges=len(edges),close=a.tolist(),opening=b.tolist(),
                paired=(a+b).tolist(),reply=d.tolist())


def count(rows,channel):
    # Enumerate the product by independently sorting two groups.
    sets = [np.asarray(r[channel]) for r in rows]
    cutoff = sum(x[r['truth']] for r,x in zip(rows,sets,strict=True))
    left = np.add.outer(sets[0],sets[1]).ravel()
    right = np.sort(np.add.outer(sets[2],sets[3]).ravel() if len(sets)==4 else sets[2])
    tail = int(np.sum(len(right)-np.searchsorted(right,cutoff-1.e-8-left)))
    return dict(tail=tail,p=tail/(len(left)*len(right)))


def run():
    book = json.loads((HERE/'first_reply.json').read_bytes())
    reports = {f'L{l}-{s}':first(f'L{l}-{s}') for l,s in BOOKINGS}
    for key,r in reports.items():
        main = book['observations'][key]['sign']
        if main['truth']!=r['truth'] or not np.allclose(
                r['reply'],main['scores'][1],atol=1.e-9,rtol=0.):
            raise ValueError('independent evolution differs')
    scores = {}
    for group in ['L1','L2','shorter']:
        rows = [r for k,r in reports.items() if k.startswith(group)
                or (group=='shorter' and k.startswith('L2') and k!='L2-6093')]
        scores[group] = {k:count(rows,k) for k in ['close','opening','paired','reply']}
    return dict(scores=scores,observations=reports)


if __name__=='__main__':
    results = run()
    (HERE/'seam_reply.json').write_text(json.dumps(results,indent=2,allow_nan=False)+'\n')
    print(results['scores'])
