"""Colour-entangled fragments on the same nine homes and their World projections."""

import json

import numpy as np

from ..world.frames import frames
from . import colour_guard as guard
from . import fragment_floor as base

u = base.u
# For C and J the pivot and a lower bound on a signed resolvent.
# For the ring with a missing positive pair the pivot and an upper norm.
CERT = {
    4: ((0.817, 3.9), (2.465, 0.03), (0.802, 14.6)),
    5: ((1.002, 5.5), (2.13, 0.18), (0.984, 7.5)),
}


def register():
    reg = u.chart()
    u.profile.register(dict(reg, active=list(map(list, u.split_cost.LAYERS))))
    homes = reg["holders"]
    radii = u.radii(homes)
    seen = []
    for _, _, view in frames()[1]:
        x = np.array([view[h] for h in homes[:9]])
        v = x[5] - x[4]
        assert np.array_equal(x - x[4], radii[:, None] * v)
        seen.append(tuple(v.tolist()))
    assert len(seen) == 28 and set(seen) == {(2, 2, 2), (2, 3, 2)}
    return reg, radii


def events(words, radii):
    n = (words == 1) @ np.eye(5, dtype=int)[radii]
    paired = (n == 2).sum(1) == 3
    gap = (n[:, 0] + n[:, 1] == 3) & (n[:, 2] == 0)
    assert paired.sum() == gap.sum() == 12 and not (paired & gap).any()
    return paired, gap


def split_input(frame):
    def product(cols):
        return guard.sign(cols) * guard.sign(guard.complement(cols)) / 6

    # Outer 126 and inner 345 in positive rank order, then cross 2 with 3.
    d, e = product([0, 1, 5]), product([0, 2, 5])
    orth = (3 * e - d) / np.sqrt(8)
    return (
        np.column_stack((d, orth))
        if frame is None
        else frame.T @ np.column_stack((d, orth))
    )


def contrast(words, held, frame, steps, v, prices):
    target = [1, 1, 4, 1, 1, 1, 5, 1, 9 - held]
    (row,) = np.flatnonzero((words == target).all(1))
    x = np.zeros((len(v), 2), dtype=complex)
    x[5 * row : 5 * (row + 1)] = (
        split_input(frame) @ np.array([[1, 1], [1j, -1j]]) / np.sqrt(2)
    )
    cost = prices @ abs(v.conj().T @ x) ** 2
    visits = []
    for t in range(7):
        p = (abs(x.reshape(-1, 5, 2)) ** 2).sum(1)
        if t <= 4:
            np.testing.assert_allclose(p[:, 0], p[:, 1], atol=1e-12, rtol=0)
        visits.append(p[words[:, 1] == 1].sum(0))
        if t < 6:
            x = steps[t % 4][0] @ x
    return {
        "launch": target,
        "seat1": u.record(np.array(visits)),
        "price": u.record(cost),
    }


def trial(g, frame, held, radii):
    keep = g.data[0][:, 9] == held
    words = g.data[0][keep, :9]
    paired, gap = events(words, radii)
    ids = np.repeat(keep, 5)
    steps = [
        (g.layer(k)[ids][:, ids], g.generator(k)[ids][:, ids])
        for k in u.split_cost.LAYERS
    ]
    a, b, c, d = [gate for gate, _ in steps]
    v = u.bounds(d @ c @ b @ a)
    charge = g.data[3][keep, :9]
    electric = np.repeat((charge**2).sum(1) / 27, 5)
    e = electric @ abs(v) ** 2
    x = v
    j = np.zeros_like(e)
    for gate, h in steps:
        j += (x.conj() * (h @ x)).sum(0).real
        x = gate @ x
    prices = np.stack([e, j - e])
    star = e.argmin()
    rings = guard.WORDS[:, :3] == guard.WORDS[:, ::-1][:, :3]
    distinct = rings.sum(1) != 1
    checks = []
    predictions = []
    x = v
    for gate, _ in steps:
        y = x[np.repeat(paired, 5)]
        z = x[np.repeat(gap, 5)]
        iy = y[:, star]
        coeff = (abs(iy.conj() @ y) / np.linalg.norm(iy)) ** 2
        row = []
        for price, (alpha, bound) in zip(prices, CERT[held][:2], strict=True):
            assert (price < alpha).sum() == 1 and price[star] < alpha
            score = (coeff / (alpha - price)).sum()
            assert score > bound
            row.append(score)
        beta, limit = CERT[held][2]
        assert e.min() > beta
        gram = (z / (e - beta)) @ z.conj().T
        check = limit * np.eye(len(gram)) - gram
        root = np.linalg.cholesky(check)
        assert np.linalg.norm(check - root @ root.conj().T) < 1e-10
        checks.append(row + [np.linalg.eigvalsh(gram)[-1]])
        hits = iy.reshape(-1, 5) @ frame[distinct].T
        predictions.append([np.linalg.norm(t) ** 2 for t in (iy, hits, z[:, star])])
        x = gate @ x
    return {
        "scores": u.record(np.array(checks)),
        "minimum_line": u.record(np.array(predictions)),
        "phase": contrast(words, held, frame, steps, v, prices),
    }


def report():
    reg, radii = register()
    g = u.profile.source.guide(False)
    frame = u.embedding(g)
    return {
        "manifest": reg["manifest"],
        "homes": reg["holders"],
        "radii": radii.tolist(),
        "unit": u.UNIT,
        "scores": ["C", "J", "gap_norm"],
        "minimum_line": ["paired", "distinct", "gap"],
        "N": trial(g, frame, 4, radii),
        "P": trial(g, frame, 5, radii),
    }


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
