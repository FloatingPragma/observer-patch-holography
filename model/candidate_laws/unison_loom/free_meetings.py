"""What can an unmeasured meeting position change on the two steady Loom charts?"""
import json
from math import isqrt, prod

import numpy as np
from scipy import linalg
from flint import acb, acb_mat, arb, ctx
from sympy import factorint

from . import local_rate_rank as lr

from . import travel, travel_chart
from .travel import HERE, KEYS, ev

UNIT = ev.UNIT
SCALE = 2**40


def positions(key, chart):
    if chart == 'original':
        return travel.locations(key)
    if chart == 'fractional':
        return np.array(json.loads((HERE/'travel_chart.json').read_bytes())[key]['sites'],
                        dtype=np.int64)
    raise ValueError('unknown placement')


def differences(p, arrows, period=UNIT):
    i,j,t = arrows.T
    z = p[j]-p[i]
    z[:,3] += t*period
    return z


def clearance(edges, p, chart):
    """Integer slack on every strict leg inequality. Homes and clocks stay fixed."""
    if p.dtype != np.int64 or p.shape != (962,4) or np.any(p < -10*UNIT) or np.any(p > 10*UNIT):
        raise ValueError('chart scale')
    for name,arrows in edges.items():
        limit = 1000
        period = ev.PERIOD
        if chart == 'fractional':
            limit = 800 if name == 'hands' else 845
            period = UNIT
        z = differences(p,arrows,period)
        available = limit*z[:,3]-200*1000
        length2 = (z[:,:3]**2).sum(axis=1)
        if (np.any(available <= 0) or np.any(available > 2**31)
                or np.any(length2 > 4*UNIT**2)
                or np.any(available**2 <= 1000000*length2)):
            raise ValueError('insufficient slack on '+name)


def derivative(p, links):
    """Derivative of squared proper durations, in integer chart coordinates."""
    i,j,t = links.T
    x = differences(p,links)
    if (len(i) != 1280 or np.any(i < 0) or np.any(j < 0)
            or np.any(i >= ev.LOOP) or np.any(j >= ev.LOOP)
            or not np.array_equal(t, (j < ev.N).astype(int))
            or np.any(x[:,3] <= 0) or np.any(x[:,3] > UNIT)):
        raise ValueError('hand legs')
    out = np.zeros((len(i),ev.LOOP-ev.SEAM,3),np.int64)
    for sign, ids in ((1,i),(-1,j)):
        keep = np.flatnonzero(ids >= ev.SEAM)
        out[keep,ids[keep]-ev.SEAM] += 2*sign*x[keep,:3]
    return out.reshape(len(i),-1)


def propose(a):
    """Floating point only proposes a dyadic matrix. Check it before use."""
    q,r = linalg.qr(a.astype(float).T,mode='economic')
    b = linalg.solve_triangular(r,q.T).T
    if not np.isfinite(b).all() or np.max(abs(b)) >= 1:
        raise ArithmeticError('unstable right inverse')
    return np.rint(b*SCALE).astype(np.int64)


def verify(a,b):
    """Return exact numerators of two infinity norms. The denominator is SCALE."""
    if (a.shape != (1280,1440) or b.shape != (1440,1280)
            or a.dtype != np.int64 or b.dtype != np.int64):
        raise ValueError('matrix dimensions or storage')
    if a.min() < -4*UNIT or a.max() > 4*UNIT or b.min() < -SCALE or b.max() > SCALE:
        raise ValueError('entry bounds')
    size = int(abs(b).sum(axis=1).max())
    if 7*size > SCALE:
        raise ArithmeticError('too much displacement')
    # Every partial sum is bounded by the row one-norm of a times
    # max |b| plus SCALE, including the identity subtraction.
    if int(abs(a).sum(axis=1).max())*int(abs(b).max())+SCALE >= 2**63:
        raise ArithmeticError('accumulator')
    error = 0
    for i, row in enumerate(a):
        use = np.flatnonzero(row)
        residual = row[use]@b[use]
        residual[i] -= SCALE
        if int(abs(residual).max()) > SCALE:
            raise ArithmeticError('inverse residual')
        error = max(error,int(abs(residual).sum()))
    if 256*error > SCALE:
        raise ArithmeticError('inverse residual')
    return dict(size=size, error=error)


def squares(p, links):
    z = differences(p,links)
    return z[:,3]**2-(z[:,:3]**2).sum(axis=1)


def fixed_routes():
    """Two repeated trips with distinct analyser phases. Use the actual first link update."""
    key = 'L2-9093'
    info,tape,signs,*_ = lr.packet(key)
    codes = travel.cf.sphere._codes(info).reshape(ev.N,-1,3).astype(int)
    with ctx.workprec(lr.BITS):
        mesh,U,E,j = lr.initial(key)
        V,_,_ = lr.turn(mesh,U,E,j[0])
        reset = acb_mat([[1],[0],[0],[1],[0]])
        result = []
        links = ev.edges(travel.read(key))['hands']
        for i,k in ((102,103),(107,106)):
            legs = [i,960+k]
            contact = int(links[i,1])
            e = contact-ev.SEAM
            code = codes[i,:2,0]
            if (not ((code//27+code//9%3)%2==1).all()
                    or links[960+k,0]!=contact or set(mesh.pair[e])!={i,k}
                    or not signs[:2,[i,k]].all() or not (abs(j[:2,e])==1).all()):
                raise ValueError('missing meeting')
            H = lr.support.generator(mesh.port[e])
            cross = []
            for t,link in enumerate((U[e],V[e])):
                a,b = (arb(float(tape[side][t,e])) for side in ('lo','hi'))
                x = (a-b)/(2*arb(3).sqrt())
                pulse = lr.support.eye(5)+H*acb(0,x.sin())+(H*H)*(x.cos()-1)
                if i>k:
                    link,pulse = lr.adj(link),lr.adj(pulse)
                word = link*pulse*reset
                basis = acb(0,-1) if k%2 else acb(1)
                cross.append(word[0,0].conjugate()*word[3,0]*basis/2)
            det = abs((cross[0].conjugate()*cross[1]).imag)
            if not det > .08:
                raise ArithmeticError('degenerate settings')
            result.append(dict(legs=legs,det=float(det.mid())))
    for chart in ('original','fractional'):
        sq = squares(positions(key,chart),links)
        a,b = [prod(int(sq[i]) for i in row['legs']) for row in result]
        if any(isqrt(n)**2==n for n in (a,b,a*b)):
            raise ArithmeticError('rationality test inconclusive')
    return result


def radicals():
    """Check compatibility of simultaneous phase approximation on both fixed charts."""
    classes = {}
    for key in KEYS:
        links = ev.edges(travel.read(key))['hands']
        for chart in ('original','fractional'):
            for start,n in zip(links[:,0],squares(positions(key,chart),links),strict=True):
                if n<=0:
                    raise ValueError('spacelike leg')
                a = prod(int(p)**(k//2) for p,k in factorint(int(n)).items())
                d = int(n)//(a*a)
                if d==1 or d*a*a!=n:
                    raise ValueError('rational leg or bad factorization')
                classes.setdefault(d,[]).append((a,bool(start<ev.N)))
    for group in classes.values():
        if len(group)>1 and any(departs for _,departs in group):
            raise ValueError('check repeated departure targets')
    return dict(classes=len(classes),legs=sum(map(len,classes.values())))


def certify(key):
    d = travel.read(key)
    edges = ev.edges(d)
    opposite = travel_chart.pairing()
    result = {}
    for chart in ('original','fractional'):
        p = positions(key,chart)
        if chart == 'original':
            ev.certify(d,opposite,p)
        else:
            travel_chart.certify(d,p)
        clearance(edges,p,chart)
        a = derivative(p,edges['hands'])
        result[chart] = verify(a,propose(a))
    return result


if __name__ == '__main__':
    print(json.dumps(dict(fixed=fixed_routes(),roots=radicals(),
                          shifted={key:certify(key) for key in KEYS}),indent=2))
