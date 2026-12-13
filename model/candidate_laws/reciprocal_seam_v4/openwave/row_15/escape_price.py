"""One sharp probe recovers the exposure derivative on two terminal reports."""

from copy import deepcopy
from itertools import combinations

import numpy as np

from ...runner import check
from ..row_13 import escape as e, intact, work

UNIT = 10**12
BUDGET = 27


def readings(y, sweeps):
    """Free hit probability and probed binary frequency. Include every miss."""
    x, h = np.split(y, 2, axis=1)
    h = h / sweeps
    q = x.conj().T @ h
    rate = x.conj().T @ x
    yes = (np.eye(6) - rate + (q + q.conj().T) / BUDGET) / 2
    basis = np.eye(6)
    probes = list(basis)
    for i, j in combinations(range(6), 2):
        probes.extend((basis[i] + z * basis[j]) / np.sqrt(2) for z in (1, 1j))
    weights = [(v.conj() @ yes @ v).real for v in probes]
    assert min(weights) >= 0 and max(weights) <= 1
    return dict(
        free=e.tomography(x),
        probed=np.rint(np.array(weights) * UNIT).astype(int).tolist(),
    )


def flight(mounted=False):
    """Yield views of both propagated columns at the two endpoints."""
    chart = e.m.route(12, mounted)
    data, spaces, ids = e.m.sector(12)
    w, _, _, cuts = data
    x, price, _, split = e.setup(data, spaces, ids)
    compact = (price == 12) & (cuts[:, 5] == 0) & (w[:, 5] == 1) & (w[:, 6] == 1)
    assert compact.sum() == 24 and split.sum() == 16
    assert price.max() == 244 and 244 / 27 + 11 * np.pi / 2 < BUDGET
    swaps, d = e.projection()
    s = intact.signal()
    turns = [(np.eye(5) + t - 1j * (np.eye(5) - t)) / 2 for t in swaps]
    gates = [e.m.gate(j, data, turns) for j in range(11)]
    phase = np.exp(-1j * price / 108)[:, None, None]
    v = np.concatenate([x, np.zeros_like(x)], axis=2)
    x, h = np.split(v, 2, axis=2)
    for t, layer in enumerate(chart["layers"] * 5, 1):
        # h = i times the derivative in a common duration, evaluated at one.
        # Insert the whole generator before each matching, then move both columns.
        h += (price / 108)[:, None, None] * x
        for j in layer:
            h += (np.pi / 4) * (x - work.swap(w, x, j, swaps))
        v *= phase
        for j in layer:
            gates[j](v)
        if t in (12, 20):
            yield chart, t, data, v, split, compact, d, s


def read(mounted=False):
    rows = {}
    for chart, t, _, v, split, compact, d, s in flight(mounted):
        rows[str(t)] = dict(
            split=readings(d @ v[split], t // 4),
            compact=readings(s @ v[compact], t // 4),
        )
    return dict(
        manifest=e.m.source(mounted)[0]["manifest_sha256"],
        **chart,
        unit=UNIT,
        budget=BUDGET,
        trials=rows,
    )


def verify(actual, saved):
    # Last-place changes of rounded binary means count against the stated budget.
    actual = deepcopy(actual)
    for count in saved["trials"]:
        for label in ("split", "compact"):
            for key in ("free", "probed"):
                a = actual["trials"][count][label]
                b = saved["trials"][count][label]
                assert len(a[key]) == len(b[key]) == 36
                assert all(
                    type(x) is type(y) is int
                    and 0 <= x <= UNIT
                    and 0 <= y <= UNIT
                    and abs(x - y) <= 1
                    for x, y in zip(a[key], b[key], strict=True)
                )
                a[key] = b[key]
    check(actual, saved)


if __name__ == "__main__":
    e.cli(read, __file__, verify=verify)
