"""Enclose signed links and the lowest price before opening any spectral window."""

from math import log, sqrt

from mpmath.ctx_iv import MPIntervalContext

from ...read import Unresolved, intersects
from .. import T
from . import SPAN, TRIALS

iv = MPIntervalContext()
iv.dps = 35
LOG = log(2*65536/.01)
UNIT = iv.mpf([-1, 1])


def bounds(x):
    # Widen binary conversions by more than one ulp in the reported range.
    return [float(x.a)-1e-12, float(x.b)+1e-12]


def tap(counts, power):
    if (len(counts) != 3 or any(type(x) is not int or x < 0 for x in counts)
            or sum(counts) != TRIALS):
        raise ValueError("Malformed work totals")
    missed, negative, positive = counts
    n = negative+positive
    if n == 0 or abs(missed/TRIALS-.5) > sqrt(LOG/(2*TRIALS))+1e-12:
        raise Unresolved("Complementary supplies fail their admission test")
    return SPAN**power*(iv.mpf(positive-negative)/n+UNIT*(sqrt(2*LOG/n)+1e-11))


def least(near, far):
    """Sturm bracket for the square of a bidiagonal path, with exact integer minors."""
    den = 10**14
    a = [round(x*den) for x in near]
    b = [round(x*den) for x in far]
    lo, hi = 0, 2*den
    if min(*a, *b) <= 0 or max(*a, *b) >= den:
        raise Unresolved("Outside the positive link range")
    while lo+1 < hi:
        z = (lo+hi)//2
        old, cur = 1, a[0]**2-z**2
        for j, link in enumerate(b):
            if cur <= 0:
                break
            old, cur = cur, (a[j+1]**2+link**2-z**2)*cur-(a[j]*link)**2*old
        if cur <= 0:
            hi = z
        else:
            lo = z
    # Round-off in converting each input to this grid changes the
    # bidiagonal operator norm by less than four grid units.
    return iv.mpf([max(0, lo-4), hi+4])/den


def price(links, far):
    """Monotonicity of the entrywise nonnegative inverse."""
    low = least([float(x.a) for x in links], [float(x.b) for x in far])
    high = least([float(x.b) for x in links], [float(x.a) for x in far])
    return T*iv.mpf([low.a, high.b])


def positive(x, name):
    if x.a <= 0:
        raise Unresolved(f"No resolved {name}")
    return x


def hidden_share(square, cube):
    """Lower bound on the largest share of hidden even-link variance."""
    square = positive(square, "hidden variance")
    ratio = cube**2/square**3
    if ratio.a > 1:
        raise Unresolved("Inconsistent hidden moments")
    lower = max(0., bounds(ratio)[0])
    if lower <= .5:
        return lower
    # For p >= 1/2, p^(3/2)+(1-p)^(3/2) is increasing. Concentrate
    # all remaining squared strength in one component for the upper test.
    upper = 1.
    for _ in range(42):
        x = (lower+upper)/2
        p = iv.mpf(x)
        if (p*iv.sqrt(p)+(1-p)*iv.sqrt(1-p))**2 < ratio.a:
            lower = x
        else:
            upper = x
    return lower


def recover(data):
    m = [tap(row, 1) for row in data["near"]]
    b = [positive(-tap(row, 1), "forward link") for row in data["far"]]
    if len(m) < 3 or len(b) != len(m)-1:
        raise ValueError("Incomplete path")
    fee, ax, ay, hx, hy, square, cube, fifth = [
        tap(v, p) for v, p in zip(data["taps"], (1, 1, 1, 1, 1, 2, 3, 5), strict=True)]
    ux, uy, vx, vy = -2*ax, -2*ay, 2*hx, 2*hy
    variance = -cube/b[0]-m[0]*m[1]
    normal2 = positive(32*variance/17-ux**2-uy**2, "normal even term")
    kinetic = square-fee**2-m[0]**2-variance
    speed2 = positive(2*kinetic-vx**2-vy**2, "normal speed")
    third = fifth/(b[0]*b[1])-m[0]*m[1]*m[2]-sum(m[:3])*variance
    hidden = hidden_share(normal2, 16*third/3-ux**3-uy**3)
    candidates = []
    for sign in (-1, 1):
        uz = sign*iv.sqrt(normal2)
        skew = 3*(ux**3+uy**3+uz**3)/16
        if not intersects(bounds(skew), bounds(third)):
            continue
        near = [x-3*(ux+uy+uz)/4 for x in m]
        # An even normal period admits both 0 and π. Positive surface
        # corrections locate the minimum at zero lateral pitch.
        if ux.a <= 0 or uy.a <= 0:
            raise Unresolved("Need a separate surface corner test")
        floor = [x+(2*uz if sign < 0 else 0) for x in near]
        threshold = price(floor, b)
        if threshold.a <= T*abs(fee).b:
            raise Unresolved("Fee may cross the occupied band")
        candidates.append(dict(near=near, far=b, even=(ux, uy, uz), speed2=speed2,
                               lateral=(vx, vy), fee=fee, rest=price(near, b),
                               threshold=threshold, corner="zero" if sign > 0 else "pi",
                               mean=m, variance=variance, kinetic=kinetic, skew=skew,
                               hidden=hidden))
    if len(candidates) != 1:
        raise Unresolved("Fifth moment leaves no unique normal sign")
    return candidates[0]


def report(fit, held):
    u, (vx, vy), normal2 = fit["even"], fit["lateral"], fit["speed2"]
    m, b = fit["mean"], fit["far"]
    fee, var = fit["fee"], fit["variance"]
    covariance = -(u[0]*vx**2+u[1]*vy**2+u[2]*normal2)/16
    expected = [
        fee**2+m[-1]**2+b[-1]**2+var+fit["kinetic"],
        m[0]*(m[0]**2+3*var+b[0]**2+fit["kinetic"]+3*fee**2)+fit["skew"]+covariance,
        b[-1]*b[-2]*(m[-1]*m[-2]*m[-3]+sum(m[-3:])*var+fit["skew"]),
    ]
    tests = [intersects(bounds(x), bounds(tap(row, power)))
             for row, x, power in zip(held, expected, (2, 3, 5), strict=True)]
    threshold = fit["threshold"]
    return dict(near=list(map(bounds, fit["near"])), far=list(map(bounds, b)),
                even=list(map(bounds, u)), speed=list(map(bounds, (vx, vy, iv.sqrt(normal2)))),
                fee=bounds(T*fee), rest=bounds(fit["rest"]), corner=fit["corner"],
                threshold=bounds(threshold), add=bounds(threshold+T*fee),
                remove=bounds(threshold-T*fee), held=tests, hidden_share=fit["hidden"])


def matching(data):
    """No path fit or price unit. Use the first seat and one complex link."""
    m = tap(data["taps"][0], 1)
    second = tap(data["taps"][5], 2)
    third, fourth, imag = [tap(row, p) for row, p in zip(data["extra"], (3, 4, 1), strict=True)]
    link = tap(data["near"][0], 1)**2+imag**2
    variance = positive(second-m**2, "launch variance")
    skew = third-3*m*second+2*m**3
    central = fourth-4*m*third+6*m**2*second-3*m**4
    kurtosis = central/variance**2
    gram = variance*central-variance**3-skew**2
    ratio = variance/positive(link, "resolved alternative")
    return dict(ratio=bounds(ratio), gram=bounds(gram), kurtosis=bounds(kurtosis),
                excludes_two_prices=bool(gram.a > 0),
                excludes_multiple_swaps=bool(kurtosis.b < 2))
