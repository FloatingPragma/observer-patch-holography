"""Timing in one local closing record. Geometry is never fitted to the onsets."""

from pathlib import Path
import json
from math import pi
import numpy as np

from ...unison_reply import packet
from ...unison_loom import reader
from .. import acquire as ordinary, chart
from . import acquire


HERE = Path(__file__).parent
SOURCE = 23
RHO = 0.98
SPEED = 1.07
LEVELS = (1e-10, 1e-12, 1e-8)


def placement(info):
    m = reader.layout(info)
    np.testing.assert_array_equal(m.pair[SOURCE], [8, 18])
    n = chart.frame(chart.parents(info))[m.pair].sum(axis=1)
    n /= np.linalg.norm(n, axis=1)[:, None]
    return n, m


def polar(n, rho):
    p = np.column_stack((rho * n, np.full(len(n), np.sqrt(1 - rho**2))))
    c = np.clip(p @ p.T, -1.0, 1.0)
    np.fill_diagonal(c, 1)
    angle = np.arccos(c)
    # Geodesic normal coordinates in the tangent space of the 8–18 detector.
    _, _, v = np.linalg.svd(p[SOURCE][None, :], full_matrices=True)
    direction = p @ v[1:].T
    direction[SOURCE] = 0
    mask = angle[SOURCE] > 0
    direction[mask] /= np.linalg.norm(direction[mask], axis=1)[:, None]
    xyz = direction * (angle[SOURCE] / SPEED)[:, None]
    return angle, xyz


def graph(m):
    adj = np.eye(len(m.pair), dtype=bool)
    for _, ids, _ in m.rings:
        for edges in ids:
            adj[np.ix_(edges, edges)] = True
    g = adj.copy()
    result = np.zeros_like(adj, dtype=int)
    for k in (1, 2, 3):
        result[(result == 0) & g] = k
        g = g @ adj
    if not result.all():
        raise ValueError("disconnected comparison")
    return result


def first(trace, ref, tol):
    diff = np.abs(trace - ref)
    hit = diff > tol
    return np.where(hit.any(axis=0), hit.argmax(axis=0) + 1, len(diff) + 1)


def summary(obs, guess):
    other = ~np.eye(30, dtype=bool)
    wrong = obs != guess[:, None, :]
    single = obs[:, :, SOURCE][other[:, SOURCE]]
    return dict(
        wrong8=int(wrong[:, :, SOURCE][other[:, SOURCE]].sum()),
        wrong_all=int(wrong.transpose(0, 2, 1)[other].sum()),
        w8=[int(np.sum(single == j)) for j in [1, 2, 3]],
        later8=int((single > 3).sum()),
    )


def report():
    (key, _, (i, t, h)), *runs = acquire.load()
    if key != (-1, 0) or len(runs) != 60:
        raise ValueError("missing control")
    base = next(
        r
        for arm, _, r in ordinary.load("fit")
        if arm == ("random", 0, 0, acquire.SEED, None)
    )
    if base[0] != i:
        raise ValueError("different reference")
    np.testing.assert_array_equal(base[2], h)
    for k in t:
        np.testing.assert_array_equal(base[1][k], t[k])
    n, m = placement(i)
    angle, xyz = polar(n, RHO)
    surface = np.arccos(np.clip(n @ n.T, -1, 1))
    prediction = np.ceil(angle / SPEED).astype(int)
    alt = np.ceil(surface / SPEED).astype(int)
    by_ring = graph(m)
    results = np.zeros((len(LEVELS), 30, 2, 30), int)
    local = []
    writes = len(h)
    for (edge, sign), _, (j, u, g) in runs:
        writes += len(g)
        if i != j:
            raise ValueError("different settled load records")
        np.testing.assert_array_equal(t["lab"], u["lab"])
        np.testing.assert_array_equal(h, g)
        for name in ("lo", "hi"):
            expected = t[name][0].copy()
            expected[edge] += sign * acquire.SHIFT
            np.testing.assert_allclose(u[name][0], expected, rtol=0, atol=1e-14)
        slot = int(sign > 0)
        for lidx, tol in enumerate(LEVELS):
            results[lidx, edge, slot] = first(u["close"], t["close"], tol)
        if edge != SOURCE:
            # Only one scalar trace and a paired reference enter this detector.
            b = first(u["close"][:, SOURCE], t["close"][:, SOURCE], LEVELS[0])
            if b != results[0, edge, slot, SOURCE]:
                raise ValueError("different local reader")
            local.append(
                dict(
                    edge=edge,
                    sign=sign,
                    origin_write=int(b),
                    predicted=int(prediction[edge, SOURCE]),
                    absolute_shift=float(
                        abs(u["close"][b - 1, SOURCE] - t["close"][b - 1, SOURCE])
                    ),
                )
            )
    y = results[0]
    if not (results > 0).all():
        raise ValueError("unmeasured arm")
    wrong = np.roll(prediction, 1, axis=0)
    return dict(
        receipts=packet.digest(acquire.paths("response")[0]),
        ordinary=packet.digest(ordinary.paths("fit")[0]),
        observer=8,
        contact=[8, 18],
        opening=acquire.SEED,
        settlements=1 + len(runs),
        writes=writes,
        deliveries=(1 + len(runs)) * 20,
        active_period=pi / (6 * np.log(3)),
        rho=RHO,
        speed=SPEED,
        local=local,
        per_tolerance=[
            dict(tolerance=t, **summary(a, prediction))
            for a, t in zip(results, LEVELS, strict=True)
        ],
        surface=summary(y, alt),
        shared_ring=summary(y, by_ring),
        roll_source=summary(y, wrong),
        tangent_singular_values=np.linalg.svd(xyz, compute_uv=False).tolist(),
        tangent_gram=(xyz @ xyz.T).tolist(),
        curvature_bounds=[(pi / 5) ** 2, (2 * pi / 5) ** 2],
    )


if __name__ == "__main__":
    data = report()
    (HERE / "read.json").write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")
    print({k: v for k, v in data.items() if k not in ("local", "tangent_gram")})
