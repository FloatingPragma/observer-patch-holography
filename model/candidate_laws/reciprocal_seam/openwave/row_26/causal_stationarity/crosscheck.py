"""Independently check the Python kernel and volume quadrature against the replay."""
from fractions import Fraction as Q
from itertools import product
from pathlib import Path
import json

import numpy as np
from numpy.polynomial.legendre import leggauss

from ....electric import repair_terms

HERE=Path(__file__).resolve().parent
a=json.loads((HERE/'aperture.json').read_text())
for word in product((-2,2),repeat=2):
    local=[]
    for c in word:
        terms=[t for t in repair_terms(*((6,0) if c==2 else (0,6))) if (t.left,t.right)==(4,5)]
        assert len(terms)==2
        assert sum(Q(t.amplitude)**2 for t in terms)==Q(1,2)
        assert all(t.collar[1]==c for t in terms)
        local.append({t.collar[0] for t in terms})
    got={tuple(s['completionCoins']) for s in a['matchingReads'] if tuple(s['word'])==word}
    assert got==set(product(*local))

for probe in a['twoLaunchControls']:
    j=Q(probe['current'])
    # Derive the two projections directly from the six-seam single-face stencil.
    # B1=-h J and B2=(-2h+6h^3) J. Both receivers are oriented around the rim.
    d=-j/9
    assert Q(probe['records'][1]['contrast'])==d
    assert Q(probe['records'][2]['contrast'])==d+(-2*j/3+6*j/27)/3

v=json.loads((HERE/'volume-witness.json').read_text())
roots=[float(Q(r)) for r in v['distinct_station_abscissas_over_R']]
def p(x):
    return np.prod([(x-r)**2 for r in roots], axis=0)
def scale(x):
    return 1+p(x)/(4*p(-1))
x,w=leggauss(56)
def quad(fun, a, b):
    return ((b-a)/2)*w@fun((b-a)/2*x+(b+a)/2)
spatial=quad(lambda t:scale(t)**3*(1-t*t),-1,1)/(4/3)
spacetime=sum(quad(lambda t:scale(t)**4*(2/3-2*t*t+4/3*np.abs(t)**3),a,b)
              for a,b in [(-1,0),(0,1)])/(2/3)
rim=quad(lambda t:scale(t)**2,-1,1)/2
for read,value in zip(v['common_coordinate_diamond'].values(),[spatial,spacetime,rim]):
    assert abs(float(Q(read['ratio_exact']))-value)<1e-12
assert abs(float(Q(v['rim_track_control']['same_marked_track_proper_length']['ratio_exact']))
           -quad(scale,-1,0))<1e-12
print('Independent native columns, two field projections and volume integrals verified.')
