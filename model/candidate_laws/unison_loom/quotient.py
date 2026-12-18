"""Finite separation at one fixed comparison and a detector-only opening test."""
from itertools import product
import json

import numpy as np
from scipy.stats import chi2

from ..unison_dwell.read import receive
from ..unison_weave import algebra as alg
from .balance import design, loops
from .law import HERE, BOOKINGS
from .reader import layout, S

PORTS = [1,0,5,1,5]


def certificate():
    """Exact rank lower bounds. A nonzero minor survives reduction modulo 101."""
    # Leave the last native seam out. Four independently variable pulses test it.
    basis = {}
    for n, sl in [(3, slice(0,3)), (2, slice(3,5))]:
        rows, pivots, indices = [], [], []
        for bits in product((0,1), repeat=len(PORTS)-1):
            w = alg.EYE
            for p,t in zip(PORTS[:-1], bits, strict=True):
                w = alg.pulse(p, alg.I**t)@w % alg.PRIME
            row = w[sl,sl].ravel()
            reduced = row.copy()
            for i, b in pivots:
                reduced = (reduced - reduced[i]*b) % alg.PRIME
            nz = np.flatnonzero(reduced)
            if nz.size:
                i = nz[0]
                pivots.append((i, reduced*pow(int(reduced[i]),-1,alg.PRIME) % alg.PRIME))
                rows.append(row)
                indices.append(list(bits))
        if len(rows)!=n*n:
            raise ArithmeticError("opening comparison does not separate this block")
        d = alg.determinant(np.array(rows))
        if not d:
            raise ArithmeticError("zero minor")
        basis[str(n)] = dict(bits=indices, determinant_mod_101=d)
    return basis


def opening(info, tape):
    m = layout(info)
    ids, = [row for corners,edges,_ in m.rings for row in edges[corners==0]]
    if m.port[ids].tolist()!=PORTS:
        raise ValueError('unexpected reference loop')
    z = np.sqrt(S)*(tape['lo'][0]-tape['hi'][0])/2
    phi = z@loops(info, design(info)[0])
    real3, _, real2, imag2 = tape['rate'][0].T
    b = real2+1j*imag2

    def lack(angle):
        return S*np.sum(np.imag(np.exp(.5j*angle)*b)**2)

    return np.array([len(b), lack(phi), lack(0.), lack(-phi),
                     np.sum(1-(real3+real2)/5), np.sum(abs(phi)>=np.pi)])


def panel(values):
    n, measured, flat, reverse, cost, folded = np.sum(values, axis=0)
    def test(q):
        return dict(chi2=q, upper_tail=chi2.sf(q, n))
    return dict(n=int(n), forward=test(measured), zero=test(flat), reverse=test(reverse),
                mean_cost=cost/n, se=np.sqrt(2/(25*S*n)), folded=int(folded))


def run():
    table = {}
    for l,s in BOOKINGS:
        key = f'L{l}-{s}'
        info,tape,_,_ = receive(HERE/'records'/key)
        table[key] = opening(info, tape)
    return dict(single_face=certificate(), trials={k:v.tolist() for k,v in table.items()},
                L1=panel([v for k,v in table.items() if k.startswith('L1-')]),
                L2=panel([v for k,v in table.items() if k.startswith('L2-')]))


if __name__=='__main__':
    result = run()
    (HERE/'quotient.json').write_text(json.dumps(result, indent=2, allow_nan=False)+'\n')
    print(result['L1'],result['L2'])
    print([v['determinant_mod_101'] for v in result['single_face'].values()])
