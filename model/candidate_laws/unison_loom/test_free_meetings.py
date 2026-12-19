"""Cross-check clock freedom with rational elimination at shared meetings."""
from collections import deque
from fractions import Fraction

import numpy as np
import pytest

from . import free_meetings as fm


def determinant(a, b, c):
    return sum(a[i]*(b[i-2]*c[i-1]-b[i-1]*c[i-2]) for i in range(3))


def independent_rank(p, links):
    # A left-null vector makes the incident directions balance at each
    # meeting. Its four coefficients must be a multiple of the cofactors.
    i,j,_ = links.T
    weights = {}
    for site in range(320,800):
        idx = np.flatnonzero((i==site)|(j==site))
        assert len(idx)==4
        rays = (p[i[idx]+j[idx]-site,:3]-p[site,:3]).tolist()
        minors = [(-1)**k*determinant(*(rays[:k]+rays[k+1:])) for k in range(4)]
        assert all(minors)
        weights[site] = dict(zip(idx,minors,strict=True))
    # A shared leg must have one coefficient at both ends. One
    # inconsistent circuit in this connected graph forces all to zero.
    seen = {}
    conflict = False
    todo = deque([(320,Fraction(1))])
    while todo:
        h,scale = todo.popleft()
        if h in seen:
            conflict |= seen[h] != scale
            continue
        seen[h] = scale
        for e,w in weights[h].items():
            peer = i[e]+j[e]-h
            if peer in weights:
                todo.append((peer,scale*w/weights[peer][e]))
    assert len(seen)==480 and conflict


@pytest.mark.parametrize('key',fm.KEYS)
def test_integer_certificates_and_rank(key):
    links = fm.ev.edges(fm.travel.read(key))['hands']
    for label,check in fm.certify(key).items():
        assert check['size'] < .136*fm.SCALE
        assert check['error'] < .00031*fm.SCALE
        p = fm.positions(key,label)
        independent_rank(p,links)
        # Exact central differences in the integer chart.
        direction = np.zeros_like(p)
        direction[320:800,:3] = np.arange(1440).reshape(-1,3)%17-8
        def square(q):
            dx = fm.differences(q,links)
            return dx[:,3]**2-(dx[:,:3]**2).sum(axis=1)
        a = fm.derivative(p,links)
        np.testing.assert_array_equal(square(p+direction)-square(p-direction),
                                      2*a@direction[320:800,:3].ravel())
        source,_,_ = links.T
        assert np.array_equal(source[:320],np.arange(320))
        assert np.all(source[320:]>=320)


def test_wrong_inverse_or_impossible_meeting_fails():
    key = fm.KEYS[-1]
    edges = fm.ev.edges(fm.travel.read(key))
    p = fm.positions(key,'original')
    a = fm.derivative(p,edges['hands'])
    with pytest.raises(ArithmeticError,match='residual'):
        fm.verify(a,np.zeros_like(a.T))
    with pytest.raises(ArithmeticError,match='displacement'):
        fm.verify(a,np.full_like(a.T,fm.SCALE))
    p[320,3] = 0
    with pytest.raises(ValueError,match='slack'):
        fm.clearance(edges,p,'original')


def test_fixed_trip_analysers_and_radicals():
    assert fm.radicals()==dict(classes=10237,legs=10240)
    key = 'L2-9093'
    info,tape,*_ = fm.lr.packet(key)
    diff = tape['lo'][:2]-tape['hi'][:2]
    rows = fm.travel.cf.design(info,diff,stop=2)
    for result in fm.fixed_routes():
        i,j = result['legs']
        moved = rows[rows['origin']==i]
        assert list(moved['age'])==[1,1]
        assert list(moved['end'])==[j-960]*2
        a,b = moved['cross']
        assert abs(abs((a.conjugate()*b).imag)-result['det'])<1.e-13


def test_contraction_and_rounding_margins():
    r = Fraction(1,32)
    assert Fraction(1,64)+r/256+12*(r/7)**2 < r
    assert Fraction(1,256)+24*r/49 < Fraction(1,50)
    m = 10**14
    assert fm.UNIT**2*(Fraction(1,m)+Fraction(1,4*m*m)) < Fraction(1,64)
