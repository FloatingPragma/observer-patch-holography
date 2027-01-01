"""Synthetic transfer of local radar phase and a third station's bearing."""

from fractions import Fraction as Q
from math import isqrt


def exact_sqrt(x):
    # On these exact controls all the discriminants are rational squares.
    if x < 0:
        raise ValueError("No real root.")
    y = Q(isqrt(x.numerator), isqrt(x.denominator))
    assert y * y == x
    return y


def w(m, lam, x):
    return 1 - 2 * m / x - lam * x * x


def infer(ya, yb, sine2, turn2):
    """Positive-turn branch. Inputs are two shape readings and two squared angles."""
    if ya * yb <= 0 or not 0 < sine2 < 1 or turn2 <= 0:
        raise ValueError("Need common signed nonzero shapes and resolved directions.")
    r = sine2 * ya / yb
    if r <= 1:
        raise ValueError("Unresolved or reversed radius order.")
    scale = turn2 / (3 * r**3 * (1 - sine2))
    a, b = scale * (r - 1) ** 2 * (r + 2), 2 * scale * (r**3 - 1)
    z = (b + exact_sqrt(b * b + 4 * a)) / 2
    m = (1 - z) / 3
    lam = 1 - 2 * m - z * z / turn2
    unit2 = 6 * m / ya
    if unit2 <= 0 or w(m, lam, 1) <= 0 or w(m, lam, r) <= 0:
        raise ValueError("No positive static solution.")
    return m, lam, unit2, r


def at_station(calibration, x):
    m, lam, unit2, _ = calibration
    wa, wx = w(m, lam, 1), w(m, lam, x)
    n2 = wx / wa
    return (n2, n2 / x**2, (1 - 3 * m / x) ** 2 / wx, -m / x**2 + lam * x, unit2 * wa)


def third(calibration, ya, yc):
    m, lam, _, b = calibration
    target = yc / ya * w(m, lam, 1)
    lo, hi = Q(1), b
    if not w(m, lam, b) / b**3 < target < w(m, lam, 1):
        raise ValueError("No intermediate marker.")
    for _ in range(60):
        mid = (lo + hi) / 2
        value = w(m, lam, mid) / mid**3
        if value == target:
            return mid
        if value > target:
            lo = mid
        else:
            hi = mid
    raise AssertionError("The synthetic intermediate radii are dyadic.")


def synthetic(m, lam, x, energy2):
    # Compute the free tides from radial derivatives of W and use a radial
    # pilot of conserved squared energy energy2 in units R_A=1, N=sqrt(W).
    f2 = w(m, lam, x)
    first = 2 * m / x**2 - 2 * lam * x
    second = -4 * m / x**3 - 2 * lam
    kr, kt = -second / 2, -first / (2 * x)
    local_freq2 = energy2 / f2
    y = 2 * (kr - kt) / local_freq2
    p2 = (f2 - x * first / 2) ** 2 / f2
    # A separate oblique light ray with impact parameter 1/3.
    return y, f2 / (9 * x * x), p2, -first / 2


def delay(m, lam, energy2, r, inverse=False):
    # Enclose the squared echo phase by midpoint sums in x or u=1/x.
    assert abs(m) <= Q(1, 10) and abs(lam) <= Q(1, 16) and 1 < r <= 2
    a, b = (1 / r, Q(1)) if inverse else (Q(1), r)
    n, scale = 2048, 10**12
    step = (b - a) / n
    total = 0
    for i in range(n):
        x = a + (2 * i + 1) * step / 2
        den = x * x - 2 * m * x**3 - lam if inverse else w(m, lam, x)
        assert den > 0
        total += scale // den
    # W>1/2. For W and u² W(1/u), lower bounds 1/2 and 1/8,
    # |first| <= .45 and 2.6, |second| <= .525 and 3.2.
    bound = 7200 if inverse else 6
    error = bound * (b - a) * step**2 / 24 + (b - a) / scale
    integral = total * step / scale
    assert integral > error
    return tuple(4 * energy2 * (integral + s * error) ** 2 for s in (-1, 1))


def azimuth(mass, wa, sa, end, direct=False, cells=2048):
    """Monotone rectangle enclosures for the azimuth in x or z=1/x."""
    assert mass < Q(1, 3) and wa > 0 and 0 < sa < 1
    low, high = (Q(1), end) if direct else (1 / end, Q(1))
    step, scale = (high - low) / cells, 10**12
    values = []
    for i in range(cells + 1):
        x = low + i * step
        if direct:
            # Exact angular-momentum integral for the generating metric.
            lam = 1 - 2 * mass - wa
            den = x**4 * wa / sa - x * x * w(mass, lam, x)
        else:
            den = (1 / sa - 1) * wa + 1 - x * x - 2 * mass * (1 - x**3)
        assert den > 0
        values.append(isqrt(scale**2 // den))
    if direct:
        values.reverse()
    assert values == sorted(values)
    return step * sum(values[:-1]) / scale, step * (sum(values[1:]) + cells) / scale


def finite_ray():
    m, lam, end = Q(1, 10), Q(0), Q(2)
    ya, sa, _, _ = synthetic(m, lam, Q(1), Q(1))
    yb, sb, _, _ = synthetic(m, lam, end, Q(1))
    observed = azimuth(m, w(m, lam, 1), sa, end, True)
    r = sb / sa * ya / yb
    n2 = sb / sa * r * r

    def candidate(mu):
        wa = (r * r - 1 - 2 * mu * (r * r - 1 / r)) / (r * r - n2)
        trial_lam = 1 - 2 * mu - wa
        # Retune the unknown pilot scale and ray impact in each rival.
        energy2 = 6 * mu * wa / ya
        assert synthetic(mu, trial_lam, r, energy2)[0] == yb
        assert sa * w(mu, trial_lam, r) / (wa * r * r) == sb
        return azimuth(mu, wa, sa, r)

    # The observed interval separates the two endpoints. By monotonicity
    # it traps the solution between them, without a turn or a flight time.
    assert candidate(Q(99, 1000))[1] < observed[0]
    assert candidate(Q(101, 1000))[0] > observed[1]
    predicted = candidate(m)
    assert max(observed[0], predicted[0]) < min(observed[1], predicted[1])
    print("One ray, azimuth bracket", *(float(x) for x in observed))


def check():
    finite_ray()
    ra, rb = Q(1), Q(2)
    for m, lam in ((Q(1, 10), Q(0)), (Q(1, 10), Q(1, 25)), (Q(-1, 10), Q(-1, 25))):
        for energy2 in (Q(1), Q(9, 4)):
            ya, sa, pa, _ = synthetic(m, lam, ra, energy2)
            yb, sb, pb, _ = synthetic(m, lam, rb, energy2)
            model = infer(ya, yb, sb / sa, pa)
            assert model == (m, lam, energy2 / w(m, lam, ra), rb)
            assert at_station(model, rb)[2] == pb
            for r in (Q(5, 4), Q(3, 2), Q(7, 4)):
                yc, sc, pc, release = synthetic(m, lam, r, energy2)
                x = third(model, ya, yc)
                n2, sine2, turn2, fall, e2 = at_station(model, x)
                assert x == r and (sine2, turn2, fall) == (sc / sa, pc, release)
                assert n2 == w(m, lam, r) / w(m, lam, ra) and e2 == energy2
                if r == Q(3, 2):
                    a, b = delay(model[0], model[1], e2, x)
                    c, d = delay(m, lam, energy2, r, True)
                    assert c <= a <= b <= d
                    if energy2 == 1:
                        print(
                            "m",
                            m,
                            "lambda",
                            lam,
                            "C spacing and sine ratios squared",
                            n2,
                            sine2,
                            "squared echo phase",
                            float(a),
                            float(b),
                        )
    # Alternate conserved pilot energy at B. The oblique ray stays fixed.
    m, lam = Q(1, 10), Q(0)
    ya, sa, pa, _ = synthetic(m, lam, ra, Q(1))
    yb, sb, _, _ = synthetic(m, lam, rb, Q(4, 9))
    false_r = sb / sa * ya / yb
    assert false_r == Q(8, 9) and false_r != rb
    for bad in ((ya, yb, sb / sa, pa), (0, 0, sb / sa, pa), (ya, ya, 1, pa)):
        try:
            infer(*bad)
        except ValueError:
            continue
        raise AssertionError("Invalid inputs accepted.")
    # Drift at C can also evade radius ordering and bias a held angle.
    r, other = Q(3, 2), Q(7, 4)
    yc, sc, _, _ = synthetic(m, lam, r, Q(1))
    yo, so, _, _ = synthetic(m, lam, other, Q(1))
    assert synthetic(m, lam, other, yo / yc)[0] == yc
    assert sc != so
    print("Station transfer, 18 intermediate markers and failed pilot transfer pass.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
