"""Independent checks of the variational and probability enclosures."""

import json
from pathlib import Path

import numpy as np
from scipy.linalg import eigvalsh

from . import continuum, enclosure, observer, record_law


def test_inertia_and_edge_assembly():
    small = np.asarray(observer.receive(0)[0]["faces"])
    mesh = continuum.split(small)
    dual, nodal = enclosure.matrices(mesh, 0.5)
    for K, M in (dual, nodal):
        vals = eigvalsh(K.toarray(), M.toarray())
        for shift in (0.25, 2.0, 7.5):
            count, error = enclosure.inertia(K, M, shift)
            assert np.min(np.abs(vals - shift)) > error
            assert count == np.sum(vals < shift)
    # Independent assembly using the three local edge basis functions.
    i, j = mesh.ravel(), np.roll(mesh, 1, axis=1).ravel()
    _, idx = np.unique(
        np.sort(np.column_stack((i, j)), axis=1), axis=0, return_inverse=True
    )
    mat = np.zeros((idx.max() + 1,) * 2)
    for ids in idx.reshape(-1, 3):
        mat[np.ix_(ids, ids)] += 16 * (3 * np.eye(3) - np.ones((3, 3)))
    np.testing.assert_allclose(
        eigvalsh(mat)[: len(mesh)], eigvalsh(dual[0].toarray()), atol=1e-11
    )


def test_marginal_cost_below_enlarged_bound():
    rng = np.random.default_rng(7)
    k = np.array([0.068, 0.225, 0.92])
    t = 13
    inputs = rng.normal(size=(4, t, len(k)))
    ref = (-record_law.H * k / 2, np.full_like(k, record_law.H))
    lo, hi = 0.95 * np.sqrt(k), 1.07 * np.sqrt(k)
    lower, upper = map(record_law.rotation, (lo, hi))
    for s in (1 / 3, 1 / 12):
        bound = enclosure.trajectory(k, s, inputs[-1], ref, lower, upper)
        for frequency in [lo, hi, (lo + hi) / 2]:
            measured = record_law.path(k, s, *inputs, record_law.rotation(frequency))
            assert np.all(measured[:, :, 0] <= bound + 1e-13)


def test_archived_band_and_brackets():
    here = Path(__file__).parent
    prior = json.loads((here / "record_law.json").read_text())
    archived = json.loads((here / "enclosure.json").read_text())
    assert [d["modes"] for d in archived] == [0, 0, 8, 27, 27, 27]
    for d, a in zip(prior[2:], archived[2:], strict=True):
        assert d["receipt"] == a["receipt"]
        for q in a["spectrum"]:
            ranks = slice(q["first"] - 1, q["last"])
            modes = np.array(d["double"])[ranks] ** 2 / 1.5
            assert q["negative"] == [q["first"], q["last"] + 1]
            assert np.all((q["low"] < modes) & (modes < q["high"]))
        if d["modes"] == 27:
            sample = next(
                r for r in a["rows"] if r["cut"] == 0.25 and r["passes"] == 32
            )
            assert sample["modes"] == 8 and 0.031 < sample["tv_upper"] < 0.033
    # Replay a complete preparation from its two inboxes and refactor its mesh.
    now = record_law.panel("prospective", {})
    assert now["receipt"] == prior[-1]["receipt"]
    check = enclosure.panel(now, {})
    for row, before in zip(now["rows"], prior[-1]["rows"], strict=True):
        for name in ("wave", "frozen", "coarser"):
            np.testing.assert_allclose(
                row[name]["log_ratio"], before[name]["log_ratio"], atol=1e-6
            )
    assert (
        next(r for r in check["rows"] if r["passes"] == 32 and r["cut"] == 0.25)[
            "tv_upper"
        ]
        < 0.033
    )
