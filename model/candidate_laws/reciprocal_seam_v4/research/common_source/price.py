"""Measure a common relative generator scale without a mass input."""

from math import asin, sqrt

import numpy as np

from ...dynamics import Sector
from ...source import check_chart
from ..contact_price.release import paths
from ..tie_code.study import source, prefix
from ..free_records.box import cli
from .tags import EVEN, ODD, PLANE, boundary, columns


def pulse(a, b, f, edge=(16, 12), count=1):
    s = Sector((edge,), {edge[0]: a, edge[1]: b}, (f,))
    v = s.evolve(count)
    return float(abs(v[1]) ** 2), float(abs(v[0] - v[1]) ** 2 / 2)


def calibrate():
    # Select the declared shortest positive branch, no inversion of a long clock.
    same = pulse(1, 2, 0)
    twice = pulse(1, 2, 0, count=2)[0]
    g = asin(sqrt(same[0]))
    assert abs(twice - 4 * same[0] * (1 - same[0])) < 2e-13
    p, o = pulse(0, 1, 0)
    unit = g * (1 - 2 * o) / p
    held = pulse(0, 5, 0, edge=(0, 16))
    inferred = g * (1 - 2 * held[1]) / held[0]
    assert abs(inferred - 9 * unit) < 2e-13
    return dict(
        equal=list(same),
        equal_second_transfer=twice,
        single=[p, o],
        held=list(held),
        g=g,
        unit=unit,
        held_ratio=inferred / unit,
    )


def table(p, h):
    prices = np.zeros(3, dtype=int)
    for w, j, a in columns(p):
        prices[j] += a * a * sum((f + h) ** 2 for f in prefix(w)[1:-1])
    assert (prices % 144 == 0).all()
    return prices // 144


def describe(h):
    def span(m):
        values = np.linalg.eigvalsh(m)
        return [float(values[0]), float(values[-1])]

    return dict(
        even=float(EVEN @ h @ EVEN),
        odd=float(ODD @ h @ ODD),
        even_odd=float(EVEN @ h @ ODD),
        all=span(h),
        zero_sum=span(PLANE.T @ h @ PLANE),
    )


def read(mounted=False):
    c = check_chart(mounted)
    chart, _ = source(mounted)
    _, _, layers = paths(mounted)
    assert layers[0] == [6, 2]
    meter = calibrate()
    matrix = []
    for p in (0, 1):
        signs = sum(boundary(p, k + 1) for k in layers[0])
        matrix.append(2 * np.eye(3) - signs / 1296)
    np.testing.assert_array_equal(*matrix)
    rows = []
    for h in (0, -1):
        squares = [table(p, h) for p in (0, 1)]
        energy = [
            meter["unit"] * np.diag(v) / 9 + meter["g"] * m
            for v, m in zip(squares, matrix, strict=True)
        ]
        rows.append(
            dict(
                incoming=h,
                square_numerators=[a.tolist() for a in squares],
                N=describe(energy[0]),
                P=describe(energy[1]),
                same_source_P_minus_N=describe(energy[1] - energy[0]),
            )
        )
    return dict(
        level1=c["manifest_sha256"],
        level202=chart["manifest_sha256"],
        calibration=meter,
        exchange_in_ninths=np.rint(matrix[0] * 9).astype(int).tolist(),
        cases=rows,
    )


if __name__ == "__main__":
    cli(read, __file__)
