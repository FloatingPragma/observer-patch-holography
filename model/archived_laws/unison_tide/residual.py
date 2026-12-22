"""Calibrated contrasts from disjoint intervals in a delivered Tide journal."""
import json

import numpy as np
from scipy.stats import chi2

from ..unison.round_screen import geometry, law as arc, receive
from ..unison_dwell import read as common
from .law import BOOKINGS, HERE
from .read import exposure
from scipy.special import expit


def contrast(edges, G, m, y, edge, pin, drive, shares, tests):
    """Columns of tests weight the final rate. No estimate of the incoming state."""
    h, s = arc.H, arc.S
    if len(y)<2 or len(y)!=len(shares) or len(y)!=len(drive):
        raise ValueError('need a complete interval of two or more reports')
    b = tests.copy()
    a = np.zeros_like(b)
    ce = np.zeros((len(G),b.shape[1]))
    cp = np.zeros_like(b)
    error = y[-1]@b
    V = (b.T@b)/(2*s)
    for j in reversed(range(len(y)-1)):
        error -= drive[j+1]@b
        mid = (shares[j]+shares[j+1])/2
        w = mid[edges].mean(axis=1)
        grad = G@b
        weighted = w[:,None]*grad
        ce -= h*weighted
        cp -= h*m*b
        a -= h*(G.T@weighted+m*m*b)
        V += (s/2)*(a.T@a+grad.T@grad+m*m*(b.T@b))
        b += h*shares[j,:,None]*a
    error -= y[0]@b+edge@ce+pin@cp
    V += (b.T@b)/(2*s)+(ce.T@ce+cp.T@cp)/s
    return error, (V+V.T)/2


def trial(folder):
    info,tape,_,receipts = common.receive(folder)
    if (tape['lab'].size or tape['rate'][:,:,3].any() or
            (0 in info['final_loads'] and 2 in info['final_loads'])):
        raise ValueError('unexpected preparation')
    n = 2**info['level']
    c = geometry.chart(info['faces'])
    G,m2 = common.matrices(c)
    rate = tape['rate'][:,:,1]
    drive = receive.loads(info,{k:v for k,v in tape.items() if k!='lab'})@G
    d = expit(-np.sqrt(1+np.arange(len(rate)))[:,None]*exposure(info,c)[:,:,0])
    mean = np.average(d,axis=1,weights=c.area)
    q = len(c.area)
    tests = np.sqrt(c.area)[:,None]*np.column_stack([np.ones(q),c.xyz])
    rows = []
    for start in range(n,len(rate)-n,n+1):
        sub = slice(start,start+n+1)
        edge = (tape['lo'][start]+tape['hi'][start])/2
        pin = tape['rate'][start,:,0]
        controls = dict(tide=d[sub],common=np.broadcast_to(mean[sub,None],d[sub].shape),
                        opposite=d[sub][:,c.opposite],fixed=np.ones_like(d[sub]),
                        no_transfer=d[sub])
        row = dict(first_write=start+1,last_write=start+n+1,checks={})
        for name,x in controls.items():
            force = drive[sub] if name!='no_transfer' else np.zeros_like(drive[sub])
            err,V = contrast(c.edges,G,np.sqrt(m2),rate[sub],edge,pin,force,x,np.eye(q))
            def quad(e,M):
                return float(e@np.linalg.solve(M,e))
            row['checks'][name] = dict(all=quad(err,V),low=quad(err@tests,tests.T@V@tests))
        rows.append(row)
    return dict(key=folder.name,level=info['level'],q=q,windows=rows,
                sha256=receipts[0]['active_sha256'])


def summarize(trials):
    rows = [r for t in trials for r in t['windows']]
    result = dict(windows=len(rows),checks={})
    for panel in ['all','low']:
        dof = sum((t['q'] if panel=='all' else 4)*len(t['windows']) for t in trials)
        result['checks'][panel] = dict(dof=dof)
        for name in rows[0]['checks']:
            stat = sum(r['checks'][name][panel] for r in rows)
            result['checks'][panel][name] = dict(ratio=stat/dof,chi2=stat,
                upper=float(chi2.sf(stat,dof)),lower=float(chi2.cdf(stat,dof)))
    return result


def run():
    trials = [trial(HERE/'records'/f'L{level}-{seed}') for level,seed in BOOKINGS]
    totals = {str(l):summarize([t for t in trials if t['level']==l]) for l in (1,2)}
    return dict(trials=trials,summary=totals)


if __name__=='__main__':
    results = run()
    HERE.joinpath('residual.json').write_text(json.dumps(results,indent=2,allow_nan=False)+'\n')
    print(json.dumps(results['summary'],indent=2))
