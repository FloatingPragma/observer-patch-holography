"""Exterior clock reconstruction. Rational inversion after the hand intervals."""

from fractions import Fraction as Q
from hashlib import sha256
from itertools import permutations
import json
from math import isqrt
from pathlib import Path

from model.candidate_laws.reciprocal_seam.openwave.row_28.lapse_line import read as line

HERE = Path(__file__).resolve().parent
SHA = "4f106fca63bd3a7be9ad4dc9db41703f9f65d2aca9b79f655fa0d6f46f9fba82"
ORDER = "RBAL"


def down(x):
    return int(x * 10**9 // 1) / 10**9


def up(x):
    return -down(-x)


def sqrt_interval(x):
    n = 10**14
    a = isqrt(x * n * n // 1)
    return Q(a, n), Q(a + 1, n)


def flight(a, b, m, lam, n):
    """Bound the radial integral of 1/(1-m/r-lam*r²) for m,lam>=0."""
    assert 0 < a < b and m >= 0 and lam >= 0
    lo = hi = Q(0)
    dx = (b - a) / n
    for i in range(n):
        r = a + i * dx
        small = 1 - m / r - lam * (r + dx) ** 2
        large = 1 - m / (r + dx) - lam * r**2
        assert 0 < small <= large
        lo += dx / large
        hi += dx / small
    return lo, hi


def invert(z):
    """Each row has three squared ratios to the reference clock."""
    poles = []
    for a, b, d in z:
        if a == b == d:
            continue
        if d - 2 * b + a == 0:
            raise ValueError("no finite pole")
        poles.append(2 * (d - b) / (d - 2 * b + a))
    if not poles or len(set(poles)) != 1:
        raise ValueError("no common pole")
    p = poles[0]
    t = [p]
    r = [Q(1)]
    for a, b, d in z:
        c = p * a - (p - 1) * b
        if c <= 0:
            raise ValueError("invalid clock gain")
        t.append(p * a / c)
        r.append(1 / c)
    if not r[0] < r[1] < r[2]:
        raise ValueError("unordered radii")
    u, v = [(t[j + 1] - t[j]) / (r[j + 1] - r[j]) for j in range(2)]
    a, b = [r[j] ** 2 + r[j] * r[j + 1] + r[j + 1] ** 2 for j in range(2)]
    if b * u == a * v:
        raise ValueError("incompatible shifts")
    k = (b - a) / (b * u - a * v)
    lam = (u - v) / (b * u - a * v)
    m = 1 - lam - k * p
    if not all(k * (x - j) > 0 for x in t for j in range(3)):
        raise ValueError("stationary horizon crossed")
    return r, m, k, lam


def squared(r, m, k, lam):
    return [
        [(1 - (m + k * j) / x - lam * x * x) / (1 - m - k * j - lam) for j in range(4)]
        for x in r[1:]
    ]


def control():
    # Synthetic echoes. r0=2, 2µ0=.36, 2Δµ=.10, λ=1/400.
    r = [Q(2), Q(3), Q(4)]
    m, k, lam = Q(9, 25), Q(1, 10), Q(1, 400)
    lapses = [[1 - (m + k * j) / x - lam * x * x for x in r] for j in range(4)]
    z = [[f[i] / f[0] for f in lapses] for i in (1, 2)]
    y, b, h, v = invert([p[:3] for p in z])
    assert squared(y, b, h, v) == z
    assert y == [x / r[0] for x in r]
    di = flight(r[0], r[1], m, lam, 768)
    ji = flight(Q(1), y[1], b, v, 1024)
    # The absolute clock records D². The bracket uses each integral independently.
    bounds = [
        v * (1 - b - v) * ji[i] ** 2 / (lapses[0][0] * di[1 - i] ** 2) for i in (0, 1)
    ]
    assert bounds[0] < lam < bounds[1] and bounds[1] - bounds[0] < Q(1, 10**6)
    return dict(
        three_ratios_plus_check=[[str(x) for x in row] for row in z],
        inferred_radii_ratios=[str(x) for x in y],
        inverse_squared_time=[down(bounds[0]), up(bounds[1])],
    )


def compare(hands, m, lam):
    """Independent candidate branch on the four matched ray stations."""
    radii = dict(zip(ORDER, map(Q, (4, 5, 6, 7))))
    f = {i: 1 - m / x - lam * x * x for i, x in radii.items()}
    assert min(f.values()) > 0
    margin = Q(1)
    for (i, j), panel in hands.items():
        pair = sorted((radii[i], radii[j]))
        a, b = flight(*pair, m, lam, 32)
        c, d = sqrt_interval(f[i])
        e, g = sqrt_interval(f[i] / f[j])
        for key, lo, hi in (
            ("prompt_home", 2 * a * c, 2 * b * d),
            ("remote_wait", Q(8), Q(8)),
            ("waited_home", 2 * a * c + 8 * e, 2 * b * d + 8 * g),
        ):
            u, v = line.hand.elapsed(
                {"moved_and_quarter_turned": panel[key]}, line.BANKS
            )
            margin = min(margin, lo - Q(u), Q(v) - hi)
    return margin


def run():
    raw = line.OUT.read_bytes()
    assert sha256(raw).hexdigest() == SHA
    receipt = json.loads(raw)
    assert receipt["release"] == "20261203-electric-seams-v1"
    assert line.analyze(receipt) == receipt["analysis"]
    hands = {i + j: receipt["pairs"][i + j]["hand"] for i, j in permutations(ORDER, 2)}
    f, d = line.infer(hands, ORDER)
    a, b = Q(99658, 100000), Q(199684, 100000)
    x, y = Q(24641, 10**7), Q(26527, 10**7)
    assert d["RB"][0] > a and d["BL"][0] > b
    assert f["R"][1] < 1 + x and f["L"][1] < 1 + y
    a_hi, b_hi = Q(10035, 10000), Q(20037, 10000)
    assert d["RB"][1] < a_hi and d["BL"][1] < b_hi
    source = Q(33, 100)
    assert min(a, b) / (a_hi + b_hi) > source
    lmax = 2 * (1 + max(x, y)) ** 2 * (x / a + y / b) / (a + b)
    comparisons = []
    for m, lam in [(Q(0), Q(0)), (Q(1, 1000), Q(0)), (Q(1, 1000), Q(1, 40000))]:
        slack = compare(hands, m, lam)
        assert slack > 0
        comparisons.append(
            dict(twice_mass=str(m), rate_squared=str(lam), margin=down(slack))
        )
    return dict(
        release=receipt["release"],
        manifests=receipt["manifests_sha256"],
        clock_receipt_sha256=SHA,
        ports={p: receipt["ports"][p] for p in ORDER},
        min_left=float(a),
        min_right=float(b),
        inverse_lapse_excess_upper=[float(x), float(y)],
        mass_fraction=float(source),
        rate_squared_upper=up(lmax),
        rate_upper=up(sqrt_interval(lmax)[1]),
        compatible_examples=comparisons,
        synthetic=control(),
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Use assertions")
    print(json.dumps(run(), indent=2))
