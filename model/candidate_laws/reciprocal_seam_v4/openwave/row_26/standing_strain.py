"""Pressure from standing pairs, a single local emission and two guide lengths."""

import json
from hashlib import sha256
from itertools import pairwise
from pathlib import Path

import numpy as np

from ...dynamics import Sector
from ..row_27 import cell_current
from . import mechanical_wall as wall, one_visit, short_echo

OUT = Path(__file__).with_suffix(".json")


def ring(n):
    order = [0, *range(1, n, 2), *range(n - 2, 0, -2)]
    return np.argsort(order)


def emission(chart, n):
    """One pulse on the first site. Divide out the all-equal reference phase."""
    path = chart["holders"][:n]
    order = np.argsort(chart["priorities"][: n - 1])
    edges = list(pairwise(path))
    flux = [chart["field"][j] for j in order]
    sector = Sector(
        [edges[j] for j in order],
        {v: 1 + int(i == 0) for i, v in enumerate(path)},
        flux,
    )
    index = [path.index(sector.owners[x.index(2)]) for x in sector.words]
    assert [set(order[list(x)]) for x in sector.layers] == [
        set(range(1, n - 1, 2)),
        set(range(0, n - 1, 2)),
    ]
    hits = []
    for count in range(0, 9, 2):
        v = sector.evolve(count, sector.launch())[np.argsort(index)]
        v *= np.exp(1j * count * np.dot(flux, flux) / 108)
        hits.append(
            [
                [(abs(1 + sign * phase * v) ** 2 / 4).tolist() for sign in (1, -1)]
                for phase in (1, -1j)
            ]
        )
    return np.asarray(hits)


def recover(hits, q):
    x, y = (hits[:, :, 0] - hits[:, :, 1]).transpose(1, 0, 2)
    m = (x + 1j * y) @ np.cos(q * ring(x.shape[1]))
    t, d = np.linalg.solve(np.array([[m[1], -m[0]], [m[2], -m[1]]]), m[2:4])
    assert abs(m[4] - t * m[3] + d * m[2]) < 1e-12
    return dict(
        trace=[float(t.real), float(t.imag)],
        determinant=[float(d.real), float(d.imag)],
        phases=sorted((-np.angle(np.roots([1, -t, d]))).tolist()),
    )


def prepared(n, q):
    angles = q * ring(n)
    z = np.zeros((729, 2), complex)
    z[3 ** np.arange(5, 5 - n, -1)] = np.column_stack(
        (np.cos(angles), np.sin(angles))
    ) / np.sqrt(n)
    return z


def echoes(z, n):
    if n == 6:
        return short_echo.observe(z)[:4]
    values = []
    for basis in one_visit.bases():
        for ray in basis.T:
            x = short_echo.prepare(z, ray)
            y = wall.turn(x, (1, 0, 2))
            values.append(short_echo.hit(y, 0, ray))
    return np.array([np.mean(values)])


def trial(chart, pulses, n, k):
    q = np.pi - k
    wave = recover(pulses, q)
    z = prepared(n, q)
    hits = echoes(z, n)
    match = (wall.SAME @ wall.terminal(z))[: n - 1]
    p = 1 - 2 * match
    score = n * p[0] + 2 * p.sum()
    pressure = n * (4 * hits[0] - 5 / 3)
    if n == 6:
        o, m, i = short_echo.decode(hits)
        assert abs(10 * o + 4 * m + 2 * i - score) < 1e-12
    # Independent fixed inputs on the original six for the interior current.
    gates = cell_current.d.visits(chart)
    v = np.mean(cell_current.tomography(gates, k)["positive"])
    return dict(
        n=n,
        k=k,
        angles=wave,
        echo=hits.tolist(),
        matches=match.tolist(),
        score=float(score),
        pressure=float(pressure),
        current=float(v),
        transport=float(score * v**2),
    )


def read():
    data = json.loads(short_echo.OUT.read_bytes())
    chart = data["chart"]
    pulses = {n: emission(chart, n) for n in (4, 6)}
    runs = [
        trial(chart, pulses[n], n, k)
        for n, k in ((6, np.pi / 3), (4, np.pi / 2), (6, 2 * np.pi / 3))
    ]
    v, _, w = [r["current"] for r in runs]
    a, b, c = [r["pressure"] for r in runs]
    return dict(
        chart=chart,
        short_echo_sha256=sha256(short_echo.OUT.read_bytes()).hexdigest(),
        pulse={str(n): v.tolist() for n, v in pulses.items()},
        runs=runs,
        phase_residual=(a * w - c * v) / (v + w),
        score_residual=float((a + c - np.sqrt(3) * b) / (2 + np.sqrt(3))),
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2))
