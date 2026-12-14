"""Conditional stress test from a diluted entropy comparison and two local clocks."""

from fractions import Fraction as F
from hashlib import sha256
from itertools import product
import json
from math import expm1, sqrt
from pathlib import Path

from . import finite_surplus as entropy, flat_strength as source
from ..rest_reference.eligible import require
from ..row_27 import paired_lapse as clock

OUT = Path(__file__).with_suffix(".json")
EPS = F("0.00000003353")
NET = F("0.00089")
N = 2**26 + 1


def entropy_floor(ref, fraction=F(1, 100)):
    """Two undiluted rates, one common reference. Bound the KL remainder above."""
    r, c = [F(str(ref[key])) for key in ("repeat_16", "match_0_12")]
    e = F("0.00010001")
    v = F("2.64575131")
    require(v * v < 7 < (v + F("0.00000001")) ** 2, "sqrt bracket")
    triples = []
    for a, b, q in product((r - e, r + e), (c - e, c + e), (v, v + F("0.00000001"))):
        p = 3 - 4 * a
        s = (4 * b + 1 - 4 * p) / 3
        h = (1 - s) / 2 + q * (p - (1 - s) / 2)
        triples.append((s, 1 - s - h, h))
    slope = cost = F(0)
    for col, target in zip(
        zip(*triples, strict=True), [F(10, 26), F(8, 26), F(8, 26)], strict=True
    ):
        require(
            min(col) > 0 and (min(col) > target or max(col) < target),
            "unresolved weight",
        )
        w = min(col, key=lambda x: abs(x - target))
        v = abs(w - target) / (w + target)
        slope += 2 * abs(w - target) * (v + v**3 / 3)
        cost += max((x - target) ** 2 / x for x in col)
    return fraction * slope - fraction**2 * cost


def implications(area):
    """Area is an independent upper bound for eta times the flat reference area."""
    if area <= NET:
        raise ValueError("positive area must remain")
    excess = 3 * NET / (2 * area)
    tension = excess / 3 - EPS
    return dict(
        flat_area_cap=float(area),
        volume_excess_lower=float(excess),
        signed_radial_tension_lower=float(tension),
        positive_anisotropy_lower_if_y_above_097=float(
            max(0, tension) * F(5, 2) * F(".97") ** 2 / (1 + EPS)
        ),
    )


def control(src):
    """Numerical location inside a rectangle with analytic existence bounds."""
    from scipy.integrate import quad
    from scipy.optimize import brentq

    target = src["synthetic"]["profiles"]["no_offset"]
    k = target["radius_ratio"]
    excess = k**-3 - 1
    j = target["J"]
    require(0.00225 < excess < 0.00227 and 0.00978 < j < 0.00979, "changed bracket")

    def moment(a, u, volume):
        def density(x):
            q = a * x**4 + (u - a) * x ** (N - 1)
            y = sqrt(1 - 2 * q)
            return 3 * x * x * (1 - y) / y if volume else (1 - y) ** 2 / (2 * y)

        return quad(density, 0, 1, points=[1 - 40 / N], epsabs=2e-15, epsrel=2e-12)[0]

    def inner(u):
        return brentq(lambda a: moment(a, u, True) - excess, 0.005, 0.0055, xtol=2e-15)

    def energy(u):
        return 1 - sqrt(1 - 2 * u) + moment(inner(u), u, False)

    u = brentq(lambda x: energy(x) - j, 0.0096, 0.0098, xtol=2e-15)
    a = inner(u)
    z = expm1(u / (1 - 2 * u) / (N - 1))
    require(2**29 * z < 0.1, "tag drift")
    return dict(
        a=a,
        b=u - a,
        power=N,
        GM_over_R=u,
        volume_excess=moment(a, u, True),
        J=energy(u),
        relative_lapse_excess=z,
        drift_in_counts=2**29 * z,
        scaled_inward_release_at_twice_radius_if_vacuum=u / 4,
    )


def run():
    paths = [entropy.OUT, source.OUT, clock.OUT]
    raw, src, tags = [json.loads(p.read_bytes()) for p in paths]
    require(raw["source"] == src["source"] == tags["source"], "different trial")
    require(
        raw["supplied_absolute_frequency_error"] == 0.0001 and src["fraction"] == 0.01,
        "preparation",
    )
    require([a["fraction"] for a in tags["trials"]] == [0, 0.01], "wrong mix")
    d = 2**29
    require(
        tags["sends"] == [0, d]
        and all(a["receptions"] == [3, 3 + d] for a in tags["trials"]),
        "tag mismatch",
    )
    require(F(18, d - 9) < EPS, "timing allowance")
    gain = entropy_floor(raw["reference"])
    require(gain > F(".000899"), "entropy resolution")
    return dict(
        source=src["source"],
        inputs={p.name: sha256(p.read_bytes()).hexdigest() for p in paths},
        mixture=src["fraction"],
        entropy_gain_lower=float(gain),
        assumed_net_after_ceiling_errors=float(NET),
        clock_excess_cap=float(EPS),
        minimum_flat_area_for_no_tension=float(NET / (2 * EPS)),
        conditional=[implications(x) for x in (F(".614"), F(1), F(20))],
        synthetic=control(src),
        measured_stress=None,
        measured_mass=None,
    )


if __name__ == "__main__":
    print(json.dumps(run(), indent=2, allow_nan=False))
