"""A three-pair field test of the two six-holder survey conventions."""

import json
from pathlib import Path
import numpy as np
from fractions import Fraction as F

OUT = Path(__file__).with_suffix(".json")
LEVELS = (F(127, 128), F(1), F(128, 127))


def ranges(h, dual):
    t = h ** (-1 if dual else 1)
    axial = 1 / t**2
    return (t, (t + 2 * axial) / 3, (4 * t + 2 * axial) / 3)


def translate(distance, lag=0):
    return 1 / ((1 + 1j * lag) ** 2 + distance)


def infer(c):
    inverse = 1 / np.asarray(c)
    lag = inverse.imag / 2
    d = inverse.real - 1 + lag**2
    t = d[0]
    axial = (3 * d[1] - t) / 2
    return lag, t, axial, d[2] - d[1] - t


def forecast():
    out = []
    for h in LEVELS:
        for mode in ("direct", "dual"):
            d = ranges(h, mode == "dual")
            c = [1 / (1 + y) for y in d]
            out.append(
                dict(
                    h=str(h),
                    metric=mode,
                    squared_ranges=list(map(str, d)),
                    same_time=list(map(str, c)),
                    difference=str(c[0] - c[1]),
                )
            )
    return dict(
        access=access(), pairs=["288/291", "288/483", "291/483"], predictions=out
    )


def surface_probes(h, dual):
    # Ordered planar separation, matched lag, normal settings at sender and receiver.
    t, a, _ = ranges(h, dual)
    x = np.sqrt(float(t))
    z = 1 / x**2 / np.sqrt(6)
    return (
        (x, 0, 0, z, z),
        (x / np.sqrt(3), 0, 0, z, -z),
        (2 * x / np.sqrt(3), 0, 0, z, -z),
    )


def clock_pair(x, y):
    """One filter-width delay on the first receiver. Stable real gain."""
    a, b = 1 / x, 1 / y
    if abs(b.real - a.real) < 1e-10:
        raise ValueError("unresolved calibration")
    gain = (a.imag**2 - b.imag**2) / (4 * (b.real - a.real))
    if gain <= 0:
        raise ValueError("incompatible gain")
    lag = a.imag / (2 * gain)
    step = (b.imag - a.imag) / (2 * gain)
    if not 0 < step < 2:
        raise ValueError("incompatible clock step")
    d = a.real / gain + lag**2 - 1
    return d / step**2, 2 / step - 1


def access():
    from . import word_ranges as r, six_radii

    c = r.chart()
    chart = six_radii.chart()
    rows = []
    for j, ends in enumerate(c.seams):
        if set(ends).intersection(chart["holders"]):
            faces = c.sides[j]
            assert faces == ((105, 1), (105, -1))
            rows.append([j, *map(int, ends)])
    assert len(rows) == 6
    return dict(
        holders=chart["holders"],
        manifest=chart["manifest_sha256"],
        incident=rows,
        face=105,
        transverse_rank=0,
    )


def replay(waves=18):
    """Optional cross-check against the neighbouring construction in development."""
    import hashlib
    from ...research.conformal_path import normal_translation as n

    assert (
        hashlib.sha256(Path(n.__file__).read_bytes()).hexdigest()
        == "0b56b34ba5a72a531ed23daa144cce7d4c7c0979001ac869c6ee2e61b9d271be"
    )
    rows = []
    for seed in n.SEEDS:
        a = n.waves(2, waves, seed + 2)
        b = n.waves(4, waves, seed + 4)
        for h in LEVELS:
            for dual in (False, True):
                raw = np.array(
                    [n.compare(row, a, b) for row in surface_probes(h, dual)]
                )
                full = raw.sum(axis=1)
                expected = np.array([1 / (1 + float(q)) for q in ranges(h, dual)])
                rows.append(
                    dict(
                        seed=seed,
                        h=str(h),
                        dual=dual,
                        error=float(abs(full - expected).max()),
                        single_error=float(abs(raw[:, 0] - expected).max()),
                    )
                )
    return rows


if __name__ == "__main__":
    OUT.write_text(json.dumps(forecast(), indent=2) + "\n")
