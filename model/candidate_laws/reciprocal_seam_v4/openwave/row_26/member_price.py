"""First-sweep active prices for any sharp substitution of neutral upper slots."""

import json
from math import hypot, sin
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from . import member_correlation as m
from ...dynamics import RATE

OUT = Path(__file__).with_suffix(".json")
SCALE = 10**12


def transfer(e, change):
    """Probability of a lower and a neutral label trading places on a fresh edge."""
    h = hypot(RATE, ((e + change) ** 2 - e**2) / 216)
    return (RATE * sin(h) / h) ** 2


def weights(s):
    """Return one symmetric cut matrix per edge, keyed by the initial neutral homes."""
    assert set(s.initial) <= {4, 5}
    neutral = np.flatnonzero(np.array(s.initial) == 4)
    p = np.eye(len(s.initial))[:, neutral]
    readings = {}
    for layer in s.layers:
        for k in layer:
            a, b = s.edges[k]
            e = s.fluxes[0][k]
            x, y = p[a].copy(), p[b].copy()
            # A path from any one home reaches at most one bank of an unused cut.
            assert not (x * y).any()
            readings[k] = np.outer(x, y) + np.outer(y, x)
            u, v = x.sum(), y.sum()
            forward = (1 - v) * transfer(e, -3) + v / 2
            backward = (1 - u) * transfer(e, 3) + u / 2
            p[a] = (1 - forward) * x + backward * y
            p[b] = forward * x + (1 - backward) * y
    return neutral, readings


def record(s):
    neutral, matrices = weights(s)
    pairs = np.triu_indices(len(neutral), 1)
    layers = []
    for active in s.layers:
        total = sum(matrices[k] for k in active)
        layers.append(
            dict(
                contacts=[list(s.edges[k]) for k in active],
                pair_weights=[
                    np.rint(SCALE * matrices[k][pairs]).astype(int).tolist()
                    for k in active
                ],
                excess_by_single_removal=np.rint(SCALE * total.sum(1))
                .astype(int)
                .tolist(),
            )
        )
    return dict(neutral=neutral.tolist(), visits=layers)


def next_charge(f):
    """On 4078072624, read home 3 after the first repeated strict visit."""

    def gate(e):
        h = np.diag([e**2, (e + 3) ** 2]) / 108 + RATE * np.array([[1, -1], [-1, 1]])
        return expm(-1j * h)

    # Orient the active exchanges from 3 to 5 and from 5 to 4.
    e = -f - 3
    a, b = gate(e)[:, 0]
    stay = gate(-f)[0, 0]
    x = a**2 * np.exp(-2j * (e**2 + f**2) / 108)
    y = b**2 * stay * np.exp(-1j * (2 * (e + 3) ** 2 + f**2) / 108)
    base = abs(x) ** 2 + abs(y) ** 2
    readings = {
        arm: round(float(base + 2 * (x.conjugate() * y * c.conjugate()).real), 12)
        for arm, c in (
            ("intact", 1),
            ("vacancy_4", (1 - 1j) / 2),
            ("copied_3_either", 0),
        )
    }
    price = 2 * RATE * abs(a) ** 2
    signal = 2 * ((1j - 1) * x.conjugate() * y).real
    readings.update(
        price_per_odd=round(float(price), 12),
        change_per_odd=round(float(signal), 12),
        change_per_price=round(float(signal / price), 12),
    )
    return readings


def report():
    ci = m.ci
    inputs = json.loads(m.OUT.read_bytes())
    assert (
        inputs["manifest_sha256"] == ci.g.PIN
        and inputs["catalogue_sha256"] == m.nc.PINS
    )
    groups, homes, start = ci.unpack(ci.g.clock.checked(ci.DATA, ci.PIN))
    results = {}
    for x in inputs["inputs"]["examples"]:
        (r,) = np.flatnonzero(groups["id"] == x["group"])
        row = groups[r]
        assert row["repairs"] == 3 and not (row["flags"] & 3)
        assert x["key"] == [row["topology"], row["pattern"]]
        results[str(x["group"])] = dict(
            homes=homes["offset"][start[r] : start[r] + 6].tolist(),
            letters=x["letters"],
            fields={str(f): record(m.guide(x, f)) for f in m.gr.FIELDS},
        )
    assert set(results) == set(map(str, m.SAMPLES))
    return dict(
        manifest_sha256=ci.g.PIN,
        member_index_sha256=ci.PIN,
        catalogue_sha256=m.nc.PINS,
        scale=SCALE,
        price_unit="pi/4 radians per matched count, substituted minus intact",
        groups=results,
        lower_at_3_after_four_on_4078072624={
            str(f): next_charge(f) for f in m.gr.FIELDS
        },
        opposite_detuning_control_f_minus_2=next_charge(-2),
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
