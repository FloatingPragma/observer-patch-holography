"""Shared singleton transfer records on the four independent entropy drives."""

from fractions import Fraction
import json
from pathlib import Path

from flint import arb, ctx
import numpy as np

from . import joint_counters as joints
from . import two_units as units

OUT = Path(__file__).with_suffix(".json")


def labels(n, word=()):
    """All partitions of n outcomes, with canonical block names."""
    if len(word) == n:
        yield word
        return
    for i in range(max(word, default=-1) + 2):
        yield from labels(n, word + (i,))


def rates(i, lift):
    raw, _ = joints.records((i,), (5,))
    result = {}
    for ((a,), (b,)), row in raw.items():
        response = row[[2, 6, 3, 5]] @ lift
        result[int(a), int(b)] = np.array([row[0], *response])
    assert len(result) == 10 and all(x[0] > 0 for x in result.values())
    return result


def interval(x):
    return arb(x.numerator) / x.denominator


def slope(table, f, g, flux):
    pairs = {}
    rows = {}
    for (i, j), values in table.items():
        a, b = f[i], g[1 + j - i if flux else j]
        rows[a] = rows.get(a, 0) + values[0]
        pairs[a, b] = pairs.get((a, b), 0) + values
    total = [arb(0)] * 4
    for (a, _), v in pairs.items():
        price = interval(rows[a] / v[0]).log()
        total = [old + price * interval(s) for old, s in zip(total, v[1:], strict=True)]
    return total


def digits(values):
    return [round(float(x), 10) for x in values]


def panel(table, i):
    flux = []
    count = []
    for f in labels(4):
        for g in labels(3):
            if max(g):
                flux.append(slope(table, f, g, True)[2])
        for g in labels(4):
            if max(g):
                count.append(slope(table, f, g, False))
    assert len(flux) == 60 and len(count) == 210
    assert all(x < arb("-.195") for x in flux)
    wedges = [abs(h[2 * i] * arb(3).log() - h[2 * i + 1] * arb(2).log()) for h in count]
    assert all(x > arb(".0006") for x in wedges)
    identity = tuple(range(4))
    initial = {(b, a): v for (a, b), v in table.items()}
    prior = slope(initial, (0,) * 4, identity, False)
    for j, x in enumerate(prior):
        assert abs(x - int(j == 2 * i) * arb(3).log() / 2) < arb("1e-35")
    return dict(
        initial_count=digits(prior),
        flux_B_binary_range=digits([min(flux), max(flux)]),
        count_min_abs_wedge=digits([min(wedges)])[0],
        final_given_initial=digits(slope(table, identity, identity, False)),
        flux_only=digits(slope(table, (0,) * 4, identity, True)),
    )


def report():
    lift = np.array(units.coefficients().inv().tolist(), dtype=object)
    lift = np.vectorize(Fraction, otypes=[object])(lift)
    with ctx.workprec(160):
        return dict(
            release=units.n.reg.RELEASE,
            manifest_sha256=units.n.reg.DIGEST,
            per_unit=list(units.COORDS),
            step=str(units.STRENGTH),
            ends={
                name: panel(rates(i, lift), i) for i, name in enumerate(units.n.REGIONS)
            },
        )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
