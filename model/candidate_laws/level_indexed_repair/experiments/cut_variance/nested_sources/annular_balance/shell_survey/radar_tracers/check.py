"""Exact analytic tracer controls, including finite errors. No simulator input."""
from dataclasses import dataclass
from fractions import Fraction as F


@dataclass(frozen=True)
class Interval:
    lo: F
    hi: F

    @classmethod
    def around(cls, x, error):
        return cls(x-error, x+error)

    def __sub__(self, other):
        return Interval(self.lo-other.hi, self.hi-other.lo)

    def __mul__(self, other):
        products = [a*b for a in (self.lo,self.hi) for b in (other.lo,other.hi)]
        return Interval(min(products),max(products))

    def __truediv__(self, other):
        if other.lo <= 0 <= other.hi:
            raise ValueError("unresolved denominator")
        return self * Interval(1/other.hi,1/other.lo)

    def contains(self, x):
        return self.lo <= x <= self.hi


def secant_bounds(S,R,turn,clock_error,angle_error,max_accel,max_angular_accel):
    """Signed midpoint velocity enclosures from two corrected pulse pairs."""
    if min(S,R)<=2*clock_error:
        raise ValueError("unresolved clock interval")
    dt = Interval.around((S+R)/2,2*clock_error)
    vbar = (R-S)/(S+R)
    v = Interval.around(vbar,4*clock_error/(S+R)+max_accel*dt.hi/4)
    rate = Interval.around(turn,2*angle_error)/dt
    pad = max_angular_accel*dt.hi/4
    return v,Interval(rate.lo-pad,rate.hi+pad)


def fit(first, second):
    n1, w1, z1 = first
    n2, w2, z2 = second
    det = n1*w2-n2*w1
    return (z1*w2-z2*w1)/det, (n1*z2-n2*z1)/det


def flat():
    # In central Cartesian coordinates the body follows (2,T/2), without acceleration.
    points = [(F(0),F(2)),(F(3),F(5,2)),(F(16,3),F(10,3))]
    rows = []
    for T,r in points:
        assert r*r == 4+T*T/4
        v, angular = T/(4*r), 1/r**2
        rows.append((F(1),angular,1-v*v))
    A,j = fit(*rows[:2])
    assert (A,j)==(F(3,4),1)
    n,w,z=rows[2]
    assert A*n+j*w==z and j/w==points[2][1]**2
    return rows


def curved():
    # Direct geodesic data from ds²=-f(r)dt²+g(r)dr²+r²dΩ², regular at 0.
    # Compute v² from dr/dτ, dx/dr and dt/dτ before fitting any clocks or bearings.
    radii = [F(2),F(3),F(4)]
    def tracks(E,L):
        result = []
        for r in radii:
            f, g = 1+r*r/1000, 1+r*r/500
            tdot, phidot = E/f, L/r**2
            rdot2 = (E**2/f-1-L**2/r**2)/g
            assert rdot2 > 0
            v2 = (g/f)*rdot2/tdot**2
            result.append((1-v2,phidot/tdot))
        return result

    radial = tracks(F(3,2),F(0))
    second_radial = tracks(F(7,4),F(0))
    n2 = [u/radial[0][0] for u,_ in radial]
    assert n2 == [u/second_radial[0][0] for u,_ in second_radial]
    target = tracks(F(2),F(2))
    rows = [(n,w,z) for n,(z,w) in zip(n2,target)]
    A,j = fit(*rows[:2])
    f0 = 1+radii[0]**2/1000
    assert (A,j) == (f0/4,1)
    n,w,z = rows[2]
    assert z == A*n+j*w
    assert [j/w for _,w,_ in rows] == [r*r/(1+r*r/1000) for r in radii]

    # Independent angular holdout using a second tracer with opposite orientation.
    second = tracks(F(7,4),F(-1))
    assert second[2][1]==second[0][1]*target[2][1]/target[0][1]
    return rows


def interval_controls(rows):
    width = F(1,100000)
    measured = [tuple(Interval.around(value,width) for value in row) for row in rows]
    A,j = fit(*measured[:2])
    n,w,z = measured[2]
    residual = z-A*n-j*w
    assert residual.contains(0) and A.lo>0 and (j/w).lo>0
    n0,w0,z0 = rows[2]
    assert not (Interval.around(z0+F(1,32),width)-A*n-j*w).contains(0)
    # A second row indistinguishable from the first cannot establish the radius.
    try:
        fit(measured[0],measured[0])
    except ValueError:
        pass
    else:
        raise AssertionError("unresolved calibration accepted")
    return j/w


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions.")
    v,w=secant_bounds(F(8),F(12),F(1,2),F(1,100),F(1,10000),0,0)
    assert v.contains(F(1,5)) and w.contains(F(1,20))
    # Test opposite endpoint clock errors and both signs of the angular error.
    for ds in (F(-1,50),F(1,50)):
        for dr in (F(-1,50),F(1,50)):
            assert v.contains((12+dr-8-ds)/(20+ds+dr))
            for da in (F(-1,5000),F(1,5000)):
                assert w.contains((1+2*da)/(20+ds+dr))
    for survey in (flat,curved):
        rows=survey()
        A,j=fit(*rows[:2])
        band=interval_controls(rows)
        print(survey.__name__, "A, j =", A,j, "held z =", rows[2][2],
              "held C² in", f"[{float(band.lo):.6f}, {float(band.hi):.6f}]")
