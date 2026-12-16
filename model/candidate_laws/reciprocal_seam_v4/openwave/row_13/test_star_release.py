"""Test the entire entrance space and an independent route to the price law."""

import json
from math import pi

import numpy as np
from scipy.linalg import expm

from . import star_release as a


def test_all_stars_and_energy():
    s, words, price, split = a.guide()
    assert len(words) == 7920 and min(price) == 3 and min(price[split]) == 4
    ids, _ = a.rt.inputs()
    pairs = ["".join(a.rt.NAMES[ids.index(i)] for i in s.edges[k]) for k in s.layers[0]]
    assert set(pairs) == {"AJ", "DL", "BC"}
    stars = np.flatnonzero(price == 3)
    assert len(stars) == 24
    rows, u, exchange = a.first(s, stars)
    d = split[rows]
    assert np.array_equal(d, np.isin(price[rows], [4, 12]))
    # Includes all off-diagonal tests, in particular between different centres.
    np.testing.assert_allclose(
        u[d].conj().T @ u[d], a.hop(1) * np.eye(24), atol=1e-13, rtol=0
    )
    h = exchange + np.diag(price[rows] / 108)
    launch = np.searchsorted(rows, stars)
    np.testing.assert_allclose(
        u.conj().T @ h @ u, h[np.ix_(launch, launch)], atol=1e-13, rtol=0
    )
    # Controlled same price with no exchange cannot open this split.
    assert not split[stars].any()
    # The projection-sum inequality is sharp even for coherent inputs.
    entire = np.eye(len(rows))

    v = expm(-1j * h)
    both = entire[:, launch] @ entire[launch] + v[~d].conj().T @ v[~d]
    np.testing.assert_allclose(
        np.linalg.eigvalsh(both)[-1], 1 + np.sqrt(1 - a.hop(1)), atol=1e-12, rtol=0
    )


def test_report():
    saved = json.loads(a.OUT.read_text())
    live = a.report()
    for k in set(saved) - {"stars"}:
        np.testing.assert_allclose(saved[k], live[k], atol=1e-13, rtol=0)
    assert saved["all_age_sum_floor"] > 0.29289
    assert set(saved["stars"]) == set(live["stars"]) == set("ABDE")
    g = pi / 4
    w = np.hypot(g, np.array([1, 8]) / 216)
    p, q = (g * np.sin(w) / w) ** 2
    for name, item in saved["stars"].items():
        other = 0 if name == "E" else q
        for record in [item, live["stars"][name]]:
            assert record["centre"] == a.rt.inputs()[0][a.rt.NAMES.index(name)]
            np.testing.assert_allclose(
                [record["split"], record["electric_gain"]],
                [p, (p + 8 * other) / 108],
                atol=1e-13,
                rtol=0,
            )
            np.testing.assert_allclose(
                [record["prices"][k] for k in ("3", "4", "11", "12")],
                np.kron([1 - other, other], [1 - p, p]),
                atol=1e-13,
                rtol=0,
            )
