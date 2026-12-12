"""Tight six-bearing bounds on a conditional static comparison."""

from fractions import Fraction as Q
from hashlib import sha256
import json
from math import isqrt
from pathlib import Path

from .. import read as held

HERE = Path(__file__).resolve().parent
RADII = (2, 3, 4, 5, 8, 10)


def root(v):
    assert v > 0
    scale = 10**15
    lo = Q(isqrt(v.numerator * scale**2 // v.denominator), scale)
    hi = lo + Q(1, scale)
    assert lo > 0 and lo**2 <= v < hi**2
    return lo, hi


def kernel(q, t, order):
    # t brackets one signed direction cosine. Keep correlated numerators safe.
    low, high = t
    a = 1 + q * q - 2 * q * high
    b = 1 + q * q - 2 * q * low
    if order == 0:
        return 1 / root(b)[1], 1 / root(a)[0]
    assert order == 1
    return (1 - q * high) / (b * root(b)[1]), (1 - q * low) / (a * root(a)[0])


def six(q, diagonal, order):
    z = Q(0)
    if diagonal:
        a, b = root(Q(1, 3))
        t = [(a, b), (-b, -a)] * 3
    else:
        t = [(Q(1), Q(1)), (Q(-1), Q(-1))] + [(z, z)] * 4
    return [sum(kernel(q, x, order)[i] for x in t) / 6 for i in (0, 1)]


def compact(low, high):
    scale = 10**7
    return [int(low * scale // 1), -int(-high * scale // 1)]


def signed(v, low, high):
    assert low <= high and v >= 1
    p, n = (v + 1) / 2, (v - 1) / 2
    return compact(p * low - n * high, p * high - n * low)


def bounds(v, r):
    q = Q(1, r)
    one = signed(v, 1 / (1 + q) ** 2, 1 / (1 - q) ** 2)
    lo, hi = six(q, True, 1)[0], six(q, False, 1)[1]
    a, b = six(q, True, 0)[0], six(q, False, 0)[1]
    # Mean difference of clock potential at R and 2R, over the monopole.
    c, d = six(q / 2, True, 0)[0], six(q / 2, False, 0)[1]
    # Both mean potentials have the same extremal directions. Subtraction
    # of independent intervals is conservative for a common source.
    return dict(
        radius=r,
        one_release=one,
        six_release=signed(v, lo, hi),
        six_clock_interval=signed(v, 2 * a - d, 2 * b - c),
    )


def run():
    raw = (held.HERE / "readings.json").read_bytes()
    data = json.loads(raw)
    assert data == held.run()
    contributions = [Q(k["work"]) for k in data["profile"] if Q(k["work"])]
    mass = sum(contributions)
    variation = sum(map(abs, contributions))
    assert len(contributions) == 16 and sum(w < 0 for w in contributions) == 4
    assert (mass, variation) == (Q(25, 1224), Q(5615, 124848))
    v = variation / mass
    assert v == Q(1123, 510)
    from ..volume import read as volume

    controlled = Q(volume.enclosure())
    assert controlled == Q(4299, 1870)
    adjusted = bounds(controlled, 5)
    assert (
        adjusted["six_release"][0] > 9900000 and adjusted["six_release"][1] < 10100000
    )
    table = [bounds(v, r) for r in RADII]
    assert table[2]["one_release"][0] < 0 < table[3]["one_release"][0]
    assert all(
        t["six_release"][0] > 0 and t["six_clock_interval"][0] > 0 for t in table
    )
    assert (
        table[3]["six_release"][0] > 9920000 and table[3]["six_release"][1] < 10100000
    )
    # At 2d an adversarial signed placement reverses one direction.
    # Ignoring the signed character would give inward force on every bearing.
    assert bounds(Q(1), 2)["one_release"][0] > 0 > table[0]["one_release"][0]
    return dict(
        manifest_sha256=data["manifest_sha256"],
        profile_sha256=sha256(raw).hexdigest(),
        assumptions="Conditional static weak-field Green comparison. The signed profile supplies the entire effective Poisson source only in the control.",
        signed_total=str(mass),
        absolute_sum=str(variation),
        variation_ratio=str(v),
        contacts=len(contributions),
        negative_contacts=4,
        scale=10**7,
        results=table,
        adjusted_ratio=str(controlled),
        adjusted_bound=adjusted,
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Keep replay assertions enabled")
    print(json.dumps(run(), indent=2))
