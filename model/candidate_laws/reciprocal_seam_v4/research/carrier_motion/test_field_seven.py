"""Recompute electrodynamic responses without the launch decoder."""

import json
from itertools import pairwise

import numpy as np
from scipy import sparse
from scipy.linalg import expm

from ...dynamics import Sector
from . import dial_field
from . import field_seven as s
from .test_motion import same, saved


def test_seven_replay():
    ans = s.make()
    same(json.loads(json.dumps(ans)), saved("field_seven"))
    assert ans["max_mean_mismatch"] < 0.000426
    for p in ans["panels"].values():
        assert p["frequency_singular_lower"] > 0.00697
        assert p["motion_singular_lower"] > 0.2624
        assert p["quadratic_columns"] == [0, 1, 2, 3, 4, 5, 7]
        assert p["quadratic_det"] == -2250000
        assert p["counts_rank"] == 7
        np.testing.assert_allclose(
            np.square(p["XA_to_AB"]), [8 / 15, 2 / 3], atol=1e-12
        )
        for field, dim in (("ranges_squared", 3), ("whole_tap_squared", 4)):
            J = np.eye(7) - 1 / 7
            assert np.linalg.matrix_rank(J @ p[field] @ J, tol=1e-10) == dim


def test_independent_sharp_response():
    data = saved("strand_seven")
    info = saved("strand_chart")["cases"]["second"]
    nxt = {a: row[:3] for a, *row in info["rows"]}
    ports = {a: row[3:] for a, *row in info["rows"]}
    path = data["guide"]
    cells = dial_field.rings(info["guide"], nxt.__getitem__, 5)
    edges = sorted({e for _, _, c in cells for e in c})
    C = np.zeros((len(edges), len(cells)))
    for j, (_, _, c) in enumerate(cells):
        for e, v in c.items():
            C[edges.index(e), j] = v
    L = (
        sparse.csr_matrix(C / np.array([a for _, a, _ in cells]))
        @ sparse.csr_matrix(C.T)
        / 9
    )

    def edge(a, b):
        return edges.index(tuple(sorted((a, b)))), 1 if a < b else -1

    pilots = np.zeros((len(edges), 7))
    for j, (a, b) in enumerate(pairwise(path)):
        i, sgn = edge(a, b)
        pilots[i, j + 1 :] = -sgn
    v = pilots - L @ pilots
    u = 2 * v - pilots - L @ v
    for h, row in data["arms"].items():
        taps = [
            edge(a, nxt[a][ports[a].index(p)])
            for a, p in saved("strand_signs")["panels"][h]["taps"]
        ]
        q = row["inner"]
        interior = edge(*path[q : q + 2])
        r, t = taps[row["late"]]
        rec = np.array([sgn * v[i] for i, sgn in taps + [interior]] + [t * u[r]]).T
        np.testing.assert_allclose(
            rec, np.array(row["pilot"]) / data["den"], atol=5e-7, rtol=0
        )
        expected = saved("field_seven")["panels"][h]
        np.testing.assert_allclose(
            rec * np.array([18] * 5 + [162]), expected["scaled"], atol=1e-12
        )
        assert np.linalg.matrix_rank(rec[:, :4]) == 4
        X = np.array(expected["basis_fifths"])
        assert len(np.unique(X, axis=0)) == 7


def test_independent_unmonitored_release():
    data = saved("strand_seven")
    report = saved("field_seven")
    ids = data["guide"]
    sel = sorted(range(6), key=lambda i: data["links"][i][-1])
    sec = Sector(
        [(ids[i], ids[i + 1]) for i in sel], {a: int(a == ids[0]) for a in ids}, [0] * 6
    )
    order = [sec.owners.index(a) for a in ids]
    sites = np.array(sec.words)[:, order]
    z = sites[:, 0]
    for k in range(7):
        p = (abs(z) ** 2) @ sites
        for row in report["panels"].values():
            np.testing.assert_allclose(
                np.array(row["counts"][k]) / data["shots"],
                p,
                atol=report["eps"],
                rtol=0,
            )
        for m in sec.layers:
            z = expm(-1j * sec._generator(m)) @ z
