"""Rational enclosures for two velocity drift readings and the memory hypothesis."""

import json
from fractions import Fraction as Q
from math import isqrt

from model.cosmology import C, MPC, PI, PLANCK_LENGTH
from .read import N, P, HERE, digest, full, uncertainty

X, Y = Q("1.934"), Q(5)
# Convert a rate in km/s/Mpc into a velocity drift in cm/s per ten Julian years.
S = Q(C) * 100 * 315576000 * 1000 / Q(MPC)
UNIT = (Q(C) * Q(MPC) / (1000 * Q(PLANCK_LENGTH))) ** 2 / N
STEPS = 10**38


def radical(value):
    if value < 0:
        raise ValueError("Negative radicand")
    n = isqrt((value.numerator * STEPS**2) // value.denominator)
    return Q(n, STEPS), Q(n + 1, STEPS)


def shape(x, t):
    """d/vacuum rate in velocity units. t is squared dust rate / squared vacuum rate."""
    a, b = radical(1 + t)
    c, d = radical(1 / x**2 + x * t)
    return S * (a - d), S * (b - c)


def forms(t):
    a, b = shape(X, t)
    c, d = shape(Y, t)
    return (a, b), (-d, -c)


def solve(p, q):
    """Find h from near +p, far -q, with p and q positive."""
    if not (p > 0 and q > 0):
        raise ValueError("Need a positive near and a negative far velocity drift")
    lo = (Y + 1) / Y**2
    hi = (X + 1) / X**2
    for _ in range(90):
        t = (lo + hi) / 2
        (u, v), (w, z) = forms(t)
        if q * u > p * z:
            lo = t
        elif q * v < p * w:
            hi = t
        else:
            break
    # Intersect both independent divisions over the retained interval.
    (a, b), (c, d) = forms(lo)
    (e, f), (g, h) = forms(hi)
    if e <= 0 or c <= 0:
        raise ArithmeticError("insufficient resolution near a zero of a line")
    low = max(p / b, q / h)
    high = min(p / e, q / c)
    assert low <= high and high - low < Q(1, 10**16)
    return (low, high), (lo, hi)


def invert(p, q):
    return solve(p, q)[0]


def box(p, q, error):
    if error < 0:
        raise ValueError("Negative error")
    return invert(p - error, q - error)[0], invert(p + error, q + error)[1]


def enclosed(a, b, places=7):
    k = 10**places
    return [int(a * k // 1) / k, -int(-b * k // 1) / k]


def at_density(sigma):
    assert sigma > 0
    # PI is truncated far below this allowance.
    return (
        radical(UNIT * (Q(PI) - Q(1, 10**50)) / sigma)[0],
        radical(UNIT * (Q(PI) + Q(1, 10**50)) / sigma)[1],
    )


def radius(p, q, limit, lower):
    """Largest equal per-line perturbation before either rate touches the other."""
    lo, hi = Q(0), min(p, q)
    for _ in range(33):
        r = (lo + hi) / 2
        a, b = invert(p - r, q - r) if lower else invert(p + r, q + r)
        if a > limit if lower else b < limit:
            lo = r
        elif b < limit if lower else a > limit:
            hi = r
        else:
            raise ArithmeticError("ambiguous separation")
    return lo, hi


def single_witness(h, p):
    lo, hi = Q(0), (X + 1) / X**2
    assert h * shape(X, lo)[0] > p
    for _ in range(66):
        t = (lo + hi) / 2
        a, b = shape(X, t)
        if h * a > p:
            lo = t
        elif h * b < p:
            hi = t
        else:
            raise ArithmeticError("ambiguous line")
    return enclosed(lo / (1 + lo), hi / (1 + hi), 9)


def uniform_slope(cells=1024):
    """Separation along a fixed sum of signed drifts, sweeping all dust fractions."""

    def slope(x, m):
        lo, hi = radical(1 + m * (x**3 - 1))
        return x**2 / hi - 1, x**2 / lo - 1

    def ends(x):
        return (x + 1) / (x * x + x + 1)

    left, right = ends(Y), ends(X)
    bounds = []
    for i in range(cells):
        lower_end, r = (left + step * (right - left) / cells for step in (i, i + 1))
        amin, amax = slope(X, r)[0], slope(X, lower_end)[1]
        bmin, bmax = slope(Y, r)[0], slope(Y, lower_end)[1]
        assert min(amin, bmin) > 0
        tlo = amin / (amin + bmax)
        thi = amax / (amax + bmin)
        a = max(Q(0), forms(r / (1 - r))[0][0])
        b = max(Q(0), forms(lower_end / (1 - lower_end))[1][0])
        bounds.append((1 - thi) * a + tlo * b)
    return min(bounds)


def evolving(h):
    """Third line challenges an x-dependent term in the squared expansion rate."""
    x3 = Q("3.5")
    t = Q(3, 7)

    def d(x):
        # The second component is proportional to x instead of constant.
        a, b = radical(1 + t)
        c, d = radical(t * x + 1 / x)
        return (a - d) * S * h, (b - c) * S * h

    def sample(x):
        lower_end, r = d(x)
        v = Q(round(lower_end * 10**10), 10**10)
        assert max(abs(lower_end - v), abs(r - v)) < Q(1, 10**10)
        return v

    p, q = sample(X), -sample(Y)
    (lo, hi), (t0, t1) = solve(p, q)
    # Allow each measured line to vary by eps independently in the fit.
    eps = Q("0.001")
    lower, upper = box(p, q, eps)
    # t increases when q/p increases.
    tlo = solve(p + eps, q - eps)[1][0]
    thi = solve(p - eps, q + eps)[1][1]
    dmin = shape(x3, thi)[0]
    dmax = shape(x3, tlo)[1]
    fit = [r * s for r in (lower, upper) for s in (dmin, dmax)]
    held = sample(x3)
    assert min(fit) > held + eps or max(fit) < held - eps
    return dict(
        synthetic_signed_pair=[float(p), -float(q)],
        apparent_rate=enclosed(lo, hi),
        held_redshift=2.5,
        error_per_line=float(eps),
        forecast_constant=enclosed(min(fit), max(fit)),
        measured_control=enclosed(held - eps, held + eps),
    )


def result():
    test = full()
    nats = Q(test["per_unrevealed_address_log_placements_over"])
    m = Q(93, 100) * N - 91149110 - 1
    prior = HERE.parent / "acoustic_scale/projection.json"
    sky = json.loads(prior.read_text())
    rate = at_density(P)
    reference = Q(str(sky["DR2"]["Planck_reference"]["fixed_vacuum_rate_km_s_Mpc"]))
    (x, y), (u, v) = forms(Q(3, 7))
    p = Q(round(rate[0] * x * 10**10), 10**10)
    q = Q(round(rate[0] * u * 10**10), 10**10)
    rounding = Q(1, 10**10)
    assert p - rounding <= rate[0] * x <= rate[1] * y <= p + rounding
    assert q - rounding <= rate[0] * u <= rate[1] * v <= q + rounding
    comparison = radius(p, q, reference, False)
    bounds = []
    for target in map(Q, ["0", ".01", ".05", ".0876"]):
        loss = uncertainty(target) if target else 0
        sigma = (nats - loss) * m / N
        cap = at_density(sigma)[1]
        assert cap < rate[0]
        a, b = radius(p, q, cap, True)
        bounds.append(
            dict(
                error_at_most=float(target),
                density_over=enclosed(sigma, sigma, 8)[0],
                rate_below=enclosed(cap, cap)[1],
                box_radius_to_ceiling=enclosed(a, b, 9),
                prospective_per_line_error_below=enclosed(
                    (a - rounding) / 2, (b + rounding) / 2, 9
                )[0],
            )
        )
    slope = uniform_slope()
    assert slope > Q(".05691")
    uniform = (reference - rate[1]) * slope / 2
    assert uniform > Q(".01433")
    biased = Q("0.1")
    return dict(
        design_sha256=digest(HERE / "DRIFT_DESIGN.md"),
        prior_sha256=digest(prior),
        recall_sha256=digest(HERE / "recall.json"),
        release_manifest_sha256=sky["archive_context_sha256"],
        units="velocities in cm/s per ten Julian years, rates in km/s/Mpc",
        screen_rate=enclosed(*rate, 9),
        numerical_foil=float(reference),
        synthetic_drifts=[float(p), -float(q)],
        screen_dust_fraction=0.30,
        allowed_rate_by_error={
            str(r): enclosed(*box(p, q, Q(r))) for r in ["0", "0.01", "0.10", "0.5"]
        },
        foil_box_radius=enclosed(*comparison, 9),
        prospective_per_line_error_below_for_foil=enclosed(
            (comparison[0] - rounding) / 2, (comparison[1] + rounding) / 2, 9
        )[0],
        hypotheses=bounds,
        minimum_separation_per_unit_rate_over=enclosed(slope, slope, 9)[0],
        uniform_per_line_error_below_for_foil=enclosed(uniform, uniform, 9)[0],
        evolving_control=evolving(rate[0]),
        common_offset_010_mimics_rate=enclosed(*invert(p + biased, q - biased)),
        near_only_dust_fraction_for_rate_41=single_witness(Q(41), p),
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    print(json.dumps(result(), indent=2))
