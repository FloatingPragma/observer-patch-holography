"""Marked exit clocks and the finite static-ball comparison on neutral fork 204."""

import argparse
import json
from fractions import Fraction as F
from itertools import pairwise
from math import acos, asinh, tan
from pathlib import Path

from flint import arb, ctx

from ..metric import readout
from .local import local

HERE = Path(__file__).resolve().parent
PIN = "e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a"
A, B, C, D = readout.ABCD
GUIDE = (C, A, B, D)
HALF = F(1, 2)


def pulse(x, y, visits):
    """Read a single isolated path link. Word order follows increasing address."""
    u, v = sorted((x, y))
    launch = (4, 0) if x == u else (0, 4)
    law = readout.law
    state = law.release(law.launch(launch, [0]), [(u, v)], visits)
    hist = law.distribution(state)
    assert all(field == (0,) for _, field in hist)
    sharp = hist[(launch[::-1], (0,))]
    exact = (0, HALF, 1, HALF)[visits % 4]
    assert abs(sharp - exact) < 1e-13
    return F(exact)


def observed(visits):
    return {
        (x, y): pulse(x, y, visits)
        for u, v in pairwise(GUIDE)
        for x, y in ((u, v), (v, u))
    }


def ports(left, right):
    """Interior launch at A or B. Left and right are directional hop probabilities per attempt."""
    if left <= 0 or right <= 0 or left + right > 1:
        raise ValueError("both exits must be accessible")
    return left, 1 - left - right, right


def exits(rows, c):
    """Two inner homes. Return both marked transforms, eliminating detected holds."""
    a, b = rows
    l, k = a[0] / (1 - a[1]), b[0] / (1 - b[1])
    z = c * c - (1 - l) * k
    if c <= 0 or z <= 0:
        raise ValueError("divergent amplification")
    return [(c * l / z, (1 - l) * (1 - k) / z), (k * l / z, c * (1 - k) / z)]


def radius2(marks):
    left, right = marks
    return (1 - (left - right) ** 2) / (4 * left * right)


def neutral(rates):
    return [
        ports(rates[x, l] / 2, rates[x, r] / 2)
        for l, x, r in zip(GUIDE, GUIDE[1:], GUIDE[2:])
    ]


def echoes(reverse=False):
    """One tree, one launch home. Mark on separate copies. Never rewire between markers."""
    sites = GUIDE[::-1] if reverse else GUIDE
    law = readout.law
    start = sites[0]
    t = law.Sector(
        ((A, B), (B, D), (A, C)), {x: 4 * int(x == start) for x in sites}, [0] * 3
    )
    assert t.layers == ((0,), (1, 2))

    def occupied(h):
        return [int(w[t.owners.index(h)] == 4) for w in t.words]

    result = []
    for depth, h in enumerate(sites[1:], 1):
        mark = depth + 1
        z = t.evolve(mark) * occupied(h)
        assert abs(sum(abs(z) ** 2) - 2 ** (-depth)) < 1e-13
        # After the marker continue from the current layer in the same order.
        from scipy.linalg import expm

        observed = []
        for layer in range(mark + 1, 3 + 2 * depth):
            z = expm(-1j * t._generator(t.layers[(layer - 1) % 2])) @ z
            if layer % 2 == 0:
                observed.append(sum(abs(z * occupied(start)) ** 2))
        assert max(observed[:-1], default=0) < 1e-25
        expected = F(1, 4**depth) * (HALF if depth < 3 else 1)
        assert abs(observed[-1] - expected) < 1e-13
        assert len(observed) == depth - (mark // 2 - 1)
        result.append([start, h, depth, expected])
    return result


def ratio(c):
    """Outer over inner optical path on a centred proper diameter."""
    x = acos(c) / 2
    return (asinh(tan(3 * x)) / asinh(tan(x)) - 1) / 2


def calibration():
    with ctx.workprec(160):
        # Arb certifies the two comparisons, independently of the float values.
        x, y = arb(4) / 5, 1 / arb(2).sqrt()
        cases = {}
        for name, c, bound, reciprocal in (
            ("rational", x, "0.06076329", "0.07786356"),
            ("retention", y, "0.10041465", "0.12548580"),
        ):
            a = c.acos() / 2
            r = ((3 * a).sin().atanh() / a.sin().atanh() - 1) / 2
            eps = (r - 1) / (2 * (r + 1))
            assert arb(bound) < eps < arb(bound) + arb("0.00000001")
            robust = (r - 1) / (1 + 2 * r)
            assert arb(reciprocal) < robust < arb(reciprocal) + arb("0.00000001")
            assert abs(float(r) - ratio(float(c))) < 1e-13
            cases[name] = {
                "optical_ratio": round(float(r), 12),
                "min_error_free_origin_common_marker_latency": round(float(eps), 12),
                "min_error_nonnegative_station_delays_two_clocks": round(
                    float(robust), 12
                ),
            }
        return cases


def check():
    reg = readout.registration()
    assert reg["manifest"] == PIN
    contacts = {frozenset((x, y)) for _, x, y in reg["contacts"]}
    assert all(frozenset(xy) in contacts for xy in pairwise(GUIDE))
    mass = readout.primary()
    assert sum(mass.values()) == HALF
    assert mass[0] + mass[2] == mass[1] + mass[3]
    banks = {n: observed(n) for n in (1, 2, 4)}
    first = neutral(banks[1])
    fast = neutral(banks[2])
    assert first == [ports(F(1, 4), F(1, 4))] * 2 and fast == [ports(HALF, HALF)] * 2
    assert set(banks[4].values()) == {0}
    # Rational comparison setting only. No lapse or length estimate.
    c = F(4, 5)
    short = 1 / c
    marks = exits(first, c)
    assert marks == exits(fast, c)
    assert marks[0] == (F(40, 39), F(25, 39)) and marks[1] == marks[0][::-1]
    assert all(sum(m) == short / (2 - short) for m in marks)
    assert all(radius2(m) == (1 + c) * (2 * c - 1) ** 2 / 2 for m in marks)
    second = sum(exits(first, c * c)[0])
    assert second == F(25, 7)
    cutoff = 40
    tail = (1 / (2 * c)) ** cutoff * sum(marks[0])
    # Exact tail check by summing endpoint parities directly.
    a, b = (sum((1 / (2 * c)) ** m for m in range(j, cutoff + 1, 2)) for j in (1, 2))
    assert a + b + tail == sum(marks[0])
    assert 0 < tail < F(12, 10**9)
    # Same fair settings and stopping, only right-pointing trials get two visits.
    drift = [ports(x[0], y[2]) for x, y in zip(first, fast, strict=True)]
    slanted = exits(drift, c)
    assert sum(slanted[0]) != sum(slanted[1])
    assert radius2(slanted[0]) != radius2(slanted[1])
    # Raw one-link survival amplitude as a candidate geometric calibration.
    c2 = 1 - banks[1][A, B]
    assert c2 == HALF and c2 == 1 - banks[1][B, D]
    assert (1 - c2) ** 2 != 0 and 4 * c2 * c2 == 1
    return {
        "manifest": PIN,
        "sources": reg["sha256"],
        "roster": 204,
        "source_appointment_comparison": local(PIN),
        "full_tree_echoes_sender_marker_lag_joint": echoes() + echoes(True),
        "same_clock_optical_tests": calibration(),
        "path": [x + readout.BASE for x in GUIDE],
        "guarded_launch_given_strict_zero": {
            h: str(mass[readout.ABCD.index(x)] / sum(mass.values()))
            for h, x in zip("CABD", GUIDE, strict=True)
        },
        "instrument": "Supplied isolated choices, monitored v5 releases. Counts stop at C or D.",
        "hop_per_isolated_pulse": {
            str(n): {f"{x}->{y}": p for (x, y), p in v.items()}
            for n, v in banks.items()
        },
        "short_three_homes": {"trial_cosine": c, "predicted_total": short},
        "long_four_homes": {
            "A_B_left_hold_right": first,
            "double_exposure": fast,
            "A_B_marked": marks,
            "lapse_ratio": sum(marks[0]),
            "cos_squared_HR": radius2(marks[0]),
            "second_moment": second,
            "variance": second - sum(marks[0]) ** 2,
            "tail_after_40_hops": tail,
            "tail_upper_bound": 0.000000012,
        },
        "right_double_only": {
            "A_B_left_hold_right": drift,
            "A_B_marked": slanted,
            "inferred_cos_squared_HR": list(map(radius2, slanted)),
        },
        "survival_calibration": {
            "single_and_outer_link_retention_squared": c2,
            "required_outer_retention": "sqrt(2) - 1",
            "first_moment": "1 + sqrt(2)",
            "second_moment": "infinite",
            "transfer": False,
        },
    }


def render():
    return json.dumps(check(), indent=2, default=str) + "\n"


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--write", action="store_true")
    args = cli.parse_args()
    result = render()
    path = HERE / "readings.json"
    if args.write:
        path.write_text(result)
    assert path.read_text() == result
    print("Marked exit clock, two speeds, drift and retention controls verified.")
