"""A conditional radial comparison. No metric enters the v5 release."""

import json
from fractions import Fraction as F
from hashlib import sha256
from math import comb, prod

from ..baryons import guide
from .frames import admit, read
from .ruler import certificate


def source(arm):
    """Price contribution of cut 4 at count two. Error here covers receipt rounding."""
    profile = read("row_14/profile.json")
    assert (
        profile["guide_sha256"]
        == sha256((guide.HERE / "guide.json").read_bytes()).hexdigest()
    )
    assert profile["manifest"] == read("baryons/guide.json")["manifest"]
    assert profile["bin_columns"][:4] == ["E3", "q4", "q5", "before"]
    unit = profile["unit"]
    bins = profile[arm]["bins"]
    assert abs(sum(rate for _, _, _, rate, *_ in bins) - unit) * 2 <= len(bins)
    power = [((left + charge) ** 2, rate) for left, charge, _, rate, *_ in bins]
    assert max(sq for sq, _ in power) <= 36
    return F(sum(sq * rate for sq, rate in power), 108 * unit), F(
        sum(sq for sq, _ in power), 216 * unit
    )


def jet(r):
    """Return φ, F=φ'/r, F' and F'' for the compact radial variation."""
    r = F(r)
    for k in range(1, 6):
        t = r - k
        if abs(t) >= F(1, 4):
            continue

        # φ=t³ (1−16t²)^8 / (6k). Derivatives zero through order seven at the edge.
        def derivative(n, k=k, t=t):
            total = F(0)
            for j in range(9):
                d = 3 + 2 * j
                total += F(
                    comb(8, j) * (-16) ** j * prod(range(d - n + 1, d + 1)), 6 * k
                ) * t ** (d - n)
            return total

        y, a, b, c = map(derivative, range(4))
        return y, a / r, b / r - a / r**2, c / r - 2 * b / r**2 + 2 * a / r**3
    return (F(0),) * 4


def responses(r, coefficient):
    """Clock, range, volume tangent / 4π with respect to λU, and acceleration."""
    y, f, g, h = jet(r)
    omega = 1 + coefficient * g
    return (
        omega,
        r + coefficient * f,
        3 * (r * r * f - 2 * y),
        -coefficient * h / omega**2,
    )


def report():
    names = guide.PATH
    versions = admit(names)
    m, radii, _ = certificate(versions, guide.registration()[0])
    result = {"home": names[m], "radii": radii, "arms": {}}
    for arm in ("N", "P"):
        u, error = source(arm)
        assert 0 < u - error < u + error < F(1, 3)
        alternatives = {}
        for gain in (F(-1, 20), F(0), F(1, 20)):
            row = [responses(k, gain * u) for k in radii]
            assert all(z[:3] == (1, k, 0) for z, k in zip(row, radii, strict=True))
            alternatives[str(gain)] = [str(z[3]) for z in row]
        result["arms"][arm] = {
            "cut_price": str(u),
            "rounding": str(error),
            "conditional_accelerations": alternatives,
        }
    return result


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
