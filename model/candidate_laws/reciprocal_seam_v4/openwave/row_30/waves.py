"""Two time stops and independent spatial fringes of the same charged release."""

from itertools import pairwise
from math import acos, asin, cos, pi, sqrt

import numpy as np

from ...research.free_records.box import cli
from ..rest_reference import step
from ..row_02 import three_cells as short

PATH = (1207, 1204, 1192, 1236, 1239, 1238, 1244, 1247, 1245, 1237)
PITCHES = (0.0, 0.025, -0.025, 0.05, -0.05, 0.1, -0.1, 0.4, -0.4)
EPS = 1e-9


def wiring(mounted):
    step.wire(mounted)
    with np.load(step.s.RUNS / "level4-seed2026120113.npz") as a:
        raw = a["primary_rows"]
        ports, _ = step.s.native_inputs(a["neighbors"], a["reverse"], raw)
        ranks = np.ascontiguousarray(raw[:, 8:14]).view("<u2")
    links = {(i, int(j)): int(ranks[i, k]) for i, p in enumerate(ports) for k, j in p}
    assert [links[e] for e in pairwise(PATH)] == [14, 18, 17, 23, 22, 24, 16, 17, 3]
    return links


def rates(s, ix, k, *, electric_only=False, mark=False):
    """Every miss outside the chosen detector is counted in the denominator."""

    def stop(ray, n, chosen):
        x = np.zeros(10, complex)
        x[ix] = np.kron(np.exp(1j * (pi + k) * np.arange(-2, 3)) * chosen, ray) / sqrt(
            5
        )
        if electric_only:
            y = x * np.exp(-2j * n * np.array(s.electric))
        else:
            y = s.evolve(2 * n, x)
        a, b = y[ix].reshape(5, 2)[2:4]
        return [
            abs(np.vdot(ray, a)) ** 2,
            *[np.vdot(t, t).real / 2 for t in (a - b, a + 1j * b)],
        ]

    choices = np.sqrt(5) * np.eye(5) if mark else [np.ones(5)]
    data = []
    for n in (1, 2):
        p = np.mean(
            [[stop(ray, n, c) for ray in short.PROBES] for c in choices], axis=0
        )
        data.append(p)
    return dict(
        returns=[q[:, 0].tolist() for q in data], fringes=data[0][0, 1:].tolist()
    )


def time(row, n):
    b = (5 * sum(row["returns"][n - 1]) - 1) / 2
    return [acos(sqrt(min(1, max(0, b + q)))) / n for q in (7.5 * EPS, -7.5 * EPS)]


def decode(row):
    x, y = [5 * v - 1 for v in row["fringes"]]
    assert x > 0.9 and abs(x * x + y * y - 1) < 15 * EPS
    k = [asin(y + q) for q in (-5 * EPS, 5 * EPS)]
    a = time(row, 1)
    b = time(row, 2)
    assert max(a[0], b[0]) <= min(a[1], b[1])
    return dict(k=k, one=a, two=b)


def assess(row, rest, speed, transfer):
    # Forecast both directions from the spatial fringe, rest and neutral ruler.
    k = row["k"]
    low, high = sorted(map(abs, k))
    if k[0] <= 0 <= k[1]:
        low = 0.0
    target = [
        sqrt(d * d + c * r * r)
        for r, d, c in zip((low, high), rest, speed, strict=True)
    ]
    pred = [
        acos(cos(d) - p * (1 - cos(r)))
        for r, d, p in zip((low, high), rest, transfer, strict=True)
    ]
    w = row["two"]
    assert max(pred[0], w[0]) <= min(pred[1], w[1])
    return dict(
        massive=target,
        ordered=pred,
        relative_squared_error=[
            w[0] ** 2 / target[1] ** 2 - 1,
            w[1] ** 2 / target[0] ** 2 - 1,
        ],
    )


def guide(links, f, speed=None):
    s, ix, ext = short.alternating(links, f, PATH)
    cross = float(abs(s.evolve(1, np.eye(10)[ix[4]])[ix[5]]) ** 2)
    records = []
    for k in PITCHES if f is not None else (0.1,):
        rates_k = rates(s, ix, k)
        obs = decode(rates_k)
        records.append(dict(pitch=k, **rates_k, **obs))
    if f is not None:
        for r in records[1:]:
            r.update(assess(r, records[0]["two"], speed, [cross - EPS, cross + EPS]))
            x, y = r["relative_squared_error"]
            if abs(r["pitch"]) <= 0.1:
                assert -0.00035 < x <= y < 0.00035
            else:
                assert y < -0.005
    controls = {}
    for mode, kw in [("marked", dict(mark=True)), ("parked", dict(electric_only=True))]:
        controls[mode] = [rates(s, ix, k, **kw) for k in (0.0, 0.1)]
    return dict(f=f, external=ext, transfer=cross, records=records, controls=controls)


def read(mounted=False):
    links = wiring(mounted)
    neutral = guide(links, None)
    c = neutral["transfer"]
    return dict(
        release=step.s.RELEASE,
        level=4,
        seed=step.s.SEED,
        manifest_sha256=step.PIN,
        archive_sha256=step.DIGEST,
        holders=list(PATH),
        ranks=[links[e] for e in pairwise(PATH)],
        probability_sensitivity=EPS,
        counts_per_sweep=2,
        neutral=neutral,
        charged=[guide(links, f, [c - EPS, c + EPS]) for f in (-1, 0)],
        absolute_rest_energy=None,
    )


if __name__ == "__main__":
    cli(read, __file__)
