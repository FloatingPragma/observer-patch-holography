"""Shared recoil calibration without assuming a momentum function."""
from dataclasses import dataclass
from fractions import Fraction as F

from .transfer import bands, dial, UNIT


@dataclass(frozen=True)
class Bounds:
    lo: F
    hi: F

    def __post_init__(self):
        assert self.lo <= self.hi

    def __neg__(self):
        return Bounds(-self.hi, -self.lo)

    def __add__(self, other):
        b = box(other)
        return Bounds(self.lo + b.lo, self.hi + b.hi)

    __radd__ = __add__

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return (-self) + other

    def __mul__(self, other):
        b = box(other)
        corners = [x*y for x in (self.lo, self.hi) for y in (b.lo,b.hi)]
        return Bounds(min(corners),max(corners))

    __rmul__ = __mul__

    def __truediv__(self, other):
        b = box(other)
        assert b.lo*b.hi > 0
        return self*Bounds(F(1,b.hi), F(1,b.lo))

    def scaled(self, power):
        k = 10**power
        return [int(self.lo*k//1), int(-((-self.hi*k)//1))]


def box(v):
    return v if isinstance(v, Bounds) else Bounds(F(v),F(v))


def derivatives(poly, e):
    """Gain A t + B t² + ... for t=1−cos k on the isolated lowest line."""
    def at(row, order=0):
        for _ in range(order):
            row = [i*v for i,v in enumerate(row) if i]
        result = box(0)
        for c in reversed(row):
            result = result*(e-24)+c
        return result
    first = at(poly[0],1)
    a = -at(poly[1])/first
    b = -(at(poly[2]) + at(poly[1],1)*a + at(poly[0],2)*a*a/2)/first
    assert a.lo > 0
    return a, b/a


def pair(left, right):
    # Solve x*M - y*m = (y²-x²)/2 on two impulses, then test the third.
    x,y = left,right
    d = [(b*b-a*a)/2 for a,b in zip(x,y)]
    det = x[1]*y[0]-x[0]*y[1]
    M = (y[0]*d[1]-y[1]*d[0])/det
    m = (x[0]*d[1]-x[1]*d[0])/det
    miss = 2*(x[2]*M-y[2]*m-d[2])
    return M, m, miss


def series(p, duty):
    levels, poly = bands(p, duty)
    ref = Bounds(*levels[0])
    gains = [Bounds(*e)-ref for e in levels[1:]]
    assert 0 < gains[0].lo < gains[0].hi < gains[1].lo < gains[1].hi < gains[2].lo
    a, ba = derivatives(poly, ref)
    return gains, a, ba, dict(energies_x1e65=[Bounds(*v).scaled(65) for v in levels],
                              gains_x1e40=[v.scaled(40) for v in gains],
                              A_x1e30=a.scaled(30), B_over_A_x1e30=ba.scaled(30))


def comparison(duty):
    n, an, bn, data_n = series(0, duty)
    p, ap, bp, data_p = series(1, duty)
    w = [box(1-dial(j)/2) for j in range(1,4)]
    ratios = [b/a for a,b in zip(n,p)]
    assert 1 < ratios[0].lo and all(a.hi < b.lo for a,b in zip(ratios,ratios[1:]))
    assert an.hi < ap.lo and bn.hi < bp.lo
    mn,mp,miss = pair(n,p)
    assert mn.hi < 0 and mp.hi < 0 and miss.hi < 0
    # Equal independent relative error on all four gains cannot reverse this drift below this budget.
    q = (ratios[1]-ratios[0])/(ratios[1]+ratios[0])
    robust = q.lo/2
    assert ratios[1].lo*(1-robust)**2 > ratios[0].hi*(1+robust)**2
    result = dict(duty=str(duty), N=data_n, P=data_p,
                  ratio_x1e25=[v.scaled(25) for v in ratios],
                  small_impulse_ratio_x1e20=(ap/an).scaled(20),
                  relative_drift_slope_x1e30=(bp-bn).scaled(30),
                  sufficient_relative_accuracy_x1e21=int(robust*10**21),
                  forced_rest_x1e12=[mn.scaled(12),mp.scaled(12)],
                  held_squared_miss_x1e55=miss.scaled(55))
    for tag, gains in (("N",n),("P",p)):
        m, weak, held = pair(gains,w)
        assert m.lo > 0 and weak.lo > 0 and held.lo > 0
        result[tag]["with_single"] = dict(target_rounded_out=m.scaled(0), weak_rounded_out=weak.scaled(0),
                                           held_squared_miss_x1e27=held.scaled(27))
    return result
