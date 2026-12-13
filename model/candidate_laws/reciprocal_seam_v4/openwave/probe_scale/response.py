"""Signed displacement-price response on one Level 1 guide."""

from itertools import pairwise
import json
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from ... import source
from ...dynamics import Sector
from ...research.free_records.box import cli

SITES = (2, 5, 7, 4)
LINKS = tuple(pairwise(SITES))
ORDER = (1, 0, 2)
LOOPS = ((2, 5, 21, 62, 24, 2), (5, 7, 6, 20, 23, 21, 5), (7, 4, 8, 11, 9, 6, 7))
HELD = np.array([1, 1, -1])
CAL = json.loads(
    (Path(__file__).parent.parent / "slice202/intrinsic.json").read_bytes()
)
G, CHI = CAL["exchange"], CAL["electric"]


def wiring(mounted):
    info = source.check_chart(mounted)
    runs = json.loads((source.RUNS / "manifest.json").read_text())
    r = next(q for q in runs["runs"] if q["level"] == 1 and q["seed"] == info["seed"])
    with np.load(source.RUNS / r["archive"]) as a:
        raw = a["primary_rows"]
        p, _ = source.native_inputs(a["neighbors"], a["reverse"], raw)
    ranks = np.ascontiguousarray(raw[:, 8:14]).view("<u2")
    links = {(i, j): int(ranks[i, k]) for i, row in enumerate(p) for k, j in row}
    for j, loop in enumerate(LOOPS):
        assert loop[0] == loop[-1] and loop[:2] == LINKS[j]
        assert not set(loop[2:-1]).intersection(SITES)
        for a, b in pairwise(loop):
            assert links[a, b] == links[b, a] > 0
    priorities = [links[e] for e in LINKS]
    assert priorities == [10, 1, 16] and tuple(np.argsort(priorities)) == ORDER
    return dict(
        release=source.RELEASE,
        manifest_sha256=info["manifest_sha256"],
        seed=info["seed"],
        archive_sha256=source.ARCHIVE,
        sites=list(SITES),
        priorities=priorities,
        loops=list(map(list, LOOPS)),
    )


def guide(labels, u):
    return Sector(
        [LINKS[i] for i in ORDER],
        dict(zip(SITES, labels, strict=True)),
        [u[i] for i in ORDER],
    )


def position(s, t):
    return np.array([SITES.index(s.owners[w.index(t)]) for w in s.words])


def odd(s, j, v):
    return float(np.linalg.norm(v - v[s.swaps[ORDER.index(j)]]) ** 2 / 4)


def ruler():
    s = guide([4, 0, 0, 0], [0] * 3)
    modes, readings = [], []
    for n in (1, 2, 3):
        f = np.cos((np.arange(4) + 0.5) * np.pi * n / 4) / np.sqrt(2)
        v = f[position(s, 4)]
        probabilities = [odd(s, j, v) for j in range(3)]
        k = float(np.arccos(1 - sum(probabilities)))
        q = np.sin(k * np.arange(1, 4)) / np.sqrt(2)
        assert np.linalg.norm(np.diff(f) + np.sqrt(2 * sum(probabilities)) * q) < 1e-13
        readings.append(dict(odd=probabilities, k=k))
        modes.append(q)
    return readings, np.column_stack(modes)


def records(start, u, extra=None):
    labels = np.ones(4, dtype=int)
    labels[start] = 5
    s = guide(labels, np.cumsum(np.where(labels == 5, -3, 1))[:-1] + u)
    assert s.layers == ((0,), (1, 2))
    at = position(s, 5)
    E = np.asarray(s.fluxes)[:, np.argsort(ORDER)]
    assert np.array_equal(E, np.arange(1, 4) + u - 4 * (at[:, None] <= np.arange(3)))
    out = np.empty((3, 3))
    for count, layer in enumerate(s.layers, 1):
        if extra is None:
            v = s.evolve(count)
        else:
            # Detector controls outside v4.
            v = s.launch()
            delta = np.diag(np.sum((E @ extra) * E, axis=1))
            for active in s.layers[:count]:
                v = expm(-1j * (s._generator(active) + delta)) @ v
        for a in layer:
            j = ORDER[a]
            mass = (abs(v[(at == j) | (at == j + 1)]) ** 2).sum()
            destination = j + int(j >= start)
            p = (abs(v[at == destination]) ** 2).sum()
            out[j] = mass, p, odd(s, j, v)
    return out


def prices(start, rec):
    m, p, o = rec.T
    assert p.min() > 0.2
    return np.where(np.arange(3) >= start, 1, -1) * G * (m - 2 * o) / p


def forecast(start, d):
    directed = np.where(np.arange(3) >= start, 1, -1) * d
    w = np.hypot(G, d / 2)
    hop = (G * np.sin(w) / w) ** 2
    m = np.array([1 - hop[1], 1.0, hop[1]])[:: 1 if start == 1 else -1]
    p = m * hop
    return np.column_stack([m, p, (m - directed * p / G) / 2])


def trial(start, q, extra=None):
    def pair(u):
        records_pm = [records(start, sign * u, extra) for sign in (1, -1)]
        a, b = [prices(start, x) for x in records_pm]
        return dict(
            u=u.tolist(),
            plus=records_pm[0].tolist(),
            minus=records_pm[1].tolist(),
            y=((a - b) / 16).tolist(),
            center=((a + b) / 2).tolist(),
        )

    training = [pair(u) for u in np.eye(3, dtype=int)]
    K = np.array([t["y"] for t in training]).T
    base = np.array(training[0]["center"])
    assert np.max(abs(np.array([t["center"] for t in training]) - base)) < 1e-12
    predicted = forecast(start, base + 8 * K @ HELD)
    held = pair(HELD)
    assert np.max(abs(predicted - held["plus"])) < 1e-12
    assert np.max(abs(K @ HELD - held["y"])) < 1e-12
    return dict(
        launch=SITES[start],
        training=training,
        first_ratio=((q.T @ K[:, 0]) / q[0]).tolist(),
        modes=(q.T @ K @ q).tolist(),
        predicted_plus=predicted.tolist(),
        held=held,
    )


def read(mounted=False):
    chart = wiring(mounted)
    neutral, q = ruler()
    actual = trial(1, q)
    mirrored = trial(2, q)
    for t in (actual, mirrored):
        assert np.max(abs(t["modes"] - CHI * np.eye(3))) < 1e-13
    high = trial(1, q, CHI / 4 * np.outer(q[:, 2], q[:, 2]))
    blind = trial(1, q, CHI / 4 * np.diag([0, 1, 0]))
    for sign in ("plus", "minus"):
        assert (
            np.max(
                abs(np.array(blind["training"][0][sign]) - actual["training"][0][sign])
            )
            < 1e-13
        )
    return dict(
        chart=chart,
        exchange=G,
        electric=CHI,
        neutral=neutral,
        registered=actual,
        moved=mirrored,
        short_control=high,
        mixing_control=blind,
    )


if __name__ == "__main__":
    cli(read, __file__)
