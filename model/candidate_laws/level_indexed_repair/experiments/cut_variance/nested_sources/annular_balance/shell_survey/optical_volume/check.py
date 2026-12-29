"""Synthetic controls for a spherical-shell volume survey. Uses rational bounds throughout."""
from dataclasses import dataclass
from fractions import Fraction as F
from math import isqrt


@dataclass(frozen=True)
class Bounds:
    lo: F
    hi: F

    def __post_init__(self):
        assert self.lo <= self.hi

    def __add__(self, other):
        return Bounds(self.lo + other.lo, self.hi + other.hi)

    def __sub__(self, other):
        return Bounds(self.lo - other.hi, self.hi - other.lo)

    def scale(self, factor):
        assert factor >= 0
        return Bounds(factor * self.lo, factor * self.hi)

    def render(self):
        return f"[{float(self.lo):.8f}, {float(self.hi):.8f}]"


def point(value):
    v = F(value)
    return Bounds(v, v)


def sqrt_bounds(value):
    """Both comparisons are certified by squaring rational numbers."""
    assert value >= 0
    precision = 10**25
    value = F(value)
    n = isqrt(value.numerator * precision**2 // value.denominator)
    lo = F(n, precision)
    hi = lo if lo**2 == value else lo + F(1, precision)
    assert lo**2 <= value <= hi**2
    return Bounds(lo, hi)


def reciprocal_speed(t, n):
    speed = sqrt_bounds(1 - t*n*n)
    assert speed.lo > 0
    return Bounds(1 / speed.hi, 1 / speed.lo)


def received_times(weights, lapses, a, b):
    return tuple(sum((reciprocal_speed(t, n).scale(w) for w, n in zip(weights, lapses)),
                     start=point(0)) for t in (a, b))


def survey(x, fast, slow, af, bf, r, U, V, area):
    """Only instrument bounds, launch parameters and reference speeds enter this reader."""
    # U,V are the fast and slow speeds/light in a comparison cell with lapse r.
    assert 0 < af < bf and x.lo > 0 and area.lo > 0 and r > 0
    s = r*r
    assert U > 0 and V > 0 and U*U == 1-af*s and V*V == 1-bf*s
    k = bf*U**3 / (af*V**3)
    fast_shift = fast - x.scale(1/U)
    c = slow - x.scale(1/V) - fast_shift.scale(k)
    assert c.hi >= 0, "Clock records exclude the proposed static path and speed calibration"
    slope = af / (2*U**3)
    cap_fast = af*c.hi / (k*(bf-af))
    affine = x.scale(s) + (fast_shift - Bounds(F(0), cap_fast)).scale(1/slope)
    # Also enforce the earlier two-delay affine bracket and the speed ceiling.
    sa = (fast - x).scale(1/af)
    sb = (slow - x).scale(1/bf)
    lower = max(F(0), affine.lo, 2*(bf*sa.lo-af*sb.hi)/(bf-af))
    upper = min(affine.hi, 2*sa.hi, x.hi/bf)
    assert lower <= upper
    affine = Bounds(lower, upper)
    curvature = 3*bf*(bf-af) / (8*V**3)
    variance_hi = c.hi / curvature
    tangent = (affine.scale(3*r) - x.scale(r**3)).scale(F(1, 2))
    # Bound the positive volume integral first, then apply the independent area bounds.
    h_lo = max(F(0), tangent.lo, lower*sqrt_bounds(lower/x.hi).lo)
    h_hi = min(upper/sqrt_bounds(bf).lo, tangent.hi + variance_hi/(2*r))
    assert h_lo <= h_hi
    return Bounds(area.lo*h_lo, area.hi*h_hi), c, affine, variance_hi


def check(name, weights, ns, areas, r=F(1), fast_at_ref=F(4,5), slow_at_ref=F(3,5),
          error=F(0)):
    assert len(weights) == len(ns) == len(areas) and all(w > 0 for w in weights)
    assert all(n > 0 for n in ns)
    a = (1-fast_at_ref**2)/r**2
    b = (1-slow_at_ref**2)/r**2
    x = sum(weights)
    deviation = Bounds(-error, error)
    fast, slow = [v+deviation for v in received_times(weights, ns, a, b)]
    V, c, affine, variance_hi = survey(point(x)+deviation, fast, slow, a, b, r,
                                        fast_at_ref, slow_at_ref, Bounds(min(areas), max(areas)))
    truth = sum(w*area*n**3 for w, area, n in zip(weights, areas, ns))
    true_affine = sum(w*n**2 for w, n in zip(weights, ns))
    true_variance = sum(w*(n*n-r*r)**2 for w, n in zip(weights, ns))
    assert affine.lo <= true_affine <= affine.hi
    assert V.lo <= truth <= V.hi and true_variance <= variance_hi
    print(f"{name}: volume {V.render()}, simulated {float(truth):.8f}; clock contrast {c.render()}")
    return V, c, affine


if __name__ == "__main__":
    flat, c0, a0 = check("constant lapse", [F(1)], [F(1)], [F(1)])
    assert flat == a0 == point(1) and c0 == point(0)
    weights = [F(44,119), F(75,119)]
    far, cf, af = check("equal affine length", weights, [F(1,2), F(6,5)], [F(1), F(1)])
    assert cf.lo > 0 and af.lo <= 1 <= af.hi
    # An independently surveyed variable angular area in a band, and finite clock error.
    check("two areas with finite timing error", weights, [F(1,2), F(6,5)], [F(2), F(3)],
          error=F(1,10**5))
    a, c, _ = check("weak perturbation", [F(1,3), F(2,3)],
                    [F(99,100), F(102,100)], [F(1)]*2)
    assert c.lo > 0 and a.lo > 1
    # Static comparison station away from the launch clock. Here r is its calibrated lapse.
    shifted, c, _ = check("constant off-centre reference", [F(2)], [F(5,4)], [F(2)], r=F(5,4))
    assert c == point(0) and shifted == point(F(125,16))
    # Sharpness of the varying-area lower bound: B*n stays constant.
    w, n, B = [F(1), F(3)], [F(1), F(1,2)], [F(1), F(2)]
    volume = sum(wi*Bi*ni**3 for wi, Bi, ni in zip(w, B, n))
    affine = sum(wi*ni**2 for wi, ni in zip(w, n))
    reciprocal_area = sum(wi/Bi**2 for wi, Bi in zip(w, B))
    assert volume**2 * reciprocal_area == affine**3 and volume == F(7,4)
    print("A variable-area profile attains the sharp lower bound at volume 7/4.")
    try:
        survey(point(1), point(F(5,4)), point(F(5,3)-F(1,10)),
               F(9,25), F(16,25), F(1), F(4,5), F(3,5), point(1))
    except AssertionError as problem:
        assert str(problem).startswith("Clock records exclude")
    else:
        raise AssertionError("A mismatched slow timing passed the negative control")
    print("An inconsistent slow clock reading is rejected.")
