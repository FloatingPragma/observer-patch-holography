"""Find and verify the slot and speed bounds, independent of the signs."""
import json

import numpy as np
from scipy.optimize import minimize
from scipy.sparse.csgraph import shortest_path

from .travel import HERE, KEYS, read, ev, locations

U = ev.UNIT
START = 845000


def pairing():
    return np.array(json.loads((HERE/'cutoff_dimension.json').read_bytes())['certificate']['opposite'])


def fit(d):
    p = locations(d.key)/U
    p[:,3] /= .84
    o = pairing()
    rows = ev.edges(d)
    a = np.flatnonzero(np.arange(320)<o)
    opposite = ev.matrix(len(p),a,o[a])
    i,j,t = np.vstack(list(rows.values())).T
    M = ev.matrix(len(p),i,j)
    h = len(rows['hands'])
    target = np.r_[np.full(h,.8),np.full(len(i)-h,START/U)]

    def objective(u):
        x = u.reshape(-1,4)
        delta = M@x
        dt = t+delta[:,3]
        length = np.linalg.norm(delta[:,:3],axis=1)
        e = np.maximum(length-target*dt+.00025,0)
        g = M.T@np.column_stack([delta[:,:3]*(e/np.maximum(length,1.e-15))[:,None],-target*e])
        op = (opposite@x)[:,:3]
        l0 = np.linalg.norm(op,axis=1)
        r = np.minimum(l0-2.005,0)
        g[:,:3] += opposite.T@(op*(r/l0)[:,None])
        neg = np.minimum(x[320:,3]-.001,0)
        g[320:,3] += neg
        small = np.minimum(dt[:h]-.001,0)
        g[:,3] += M[:h].T@small
        g[:320,3] = 0
        return neg@neg+small@small+e@e+r@r,2*g.ravel()

    r = minimize(objective,p.ravel(),jac=True,method='L-BFGS-B',
                 options=dict(maxiter=1500,ftol=1.e-23,gtol=1.e-11,maxcor=20))
    return np.rint(r.x.reshape(-1,4)*U).astype(np.int64)


def bound(d,o):
    # A path in one pass can change tracks at every shared contact.
    # For a distance bound only, the endpoints may be reversed.
    A = np.eye(d.mesh.n,dtype=bool)
    for edges in d.mesh.visits:
        a,b = d.mesh.pair[edges].T
        A[a] = A[b] = A[a]|A[b]
    D,P = shortest_path(A|A.T,return_predecessors=True,unweighted=True)
    i = int(D[np.arange(len(o)),o].argmin())
    path = [int(o[i])]
    while path[-1]!=i:
        path.append(int(P[i,path[-1]]))
    path.reverse()
    return path


def certify(d,p):
    if p.shape!=(962,4) or p.dtype!=np.int64 or np.any(abs(p)>10*U):
        raise ValueError('invalid chart')
    if p[:320,3].any() or p[320:,3].min()<=0 or p[320:,3].max()>=U:
        raise ValueError('bad slots')
    o = pairing()
    x = p[:320,:3]
    r2 = np.sum((x-x[o])**2,axis=1)
    if len(np.unique(x,axis=0))!=320 or np.any(r2<=4*U**2):
        raise ValueError('failed opposite or distinct home check')
    tight = {}
    for label,links in ev.edges(d).items():
        i,j,t = links.T
        v = p[j]-p[i]
        dt = v[:,3]+t*U
        # An update spans two periods. Its two pieces are separately
        # bounded below by the same minimum period times their fractions.
        rate = 800 if label=='hands' else 845
        d2 = np.sum(v[:,:3]**2,axis=1)
        if np.any(d2>4*U**2) or np.any(dt<=0) or np.any((dt*rate)**2<=d2*1000000):
            raise ValueError(label+' exceeds speed ceiling')
        tight[label] = float(max(np.sqrt(d2)/dt))
    max_n = len(d.stock)-1
    if (U*999**max_n<START*1000**max_n or START*1001**max_n>U*1000**max_n):
        raise ValueError('period outside envelope')
    # For the adjusted path at v=24/25 the requisite length exceeds
    # every displacement even on the shortest permitted period.
    if 24*START<=25*800000:
        raise ValueError('insufficient turn length')
    return dict(maximum=tight,min_opposite=float(np.sqrt(r2.min())/U),path=bound(d,o))


def run():
    result = {}
    for key in KEYS:
        d = read(key)
        p = fit(d)
        cert = certify(d,p)
        print(key,cert,flush=True)
        result[key] = dict(cert,sites=p.tolist())
    return result


if __name__=='__main__':
    (HERE/'travel_chart.json').write_text(json.dumps(run(),separators=(',',':'),allow_nan=False)
                                         .replace('],[','],\n[')+'\n')
