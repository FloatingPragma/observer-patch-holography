"""Level 4 port polarities and the two central comparison triangles."""

from hashlib import sha256
from itertools import pairwise
import json
from pathlib import Path

import numpy as np

from model.candidate_laws.reciprocal_seam.particles.standard_model.gauge_mass_constraints import (
    port_service,
)
from model.executable_model.carrier import CELL_SEAMS


def guide_pairs():
    here = Path(__file__).resolve().parent
    chart = json.loads((here / "six_radii.json").read_bytes())["chart"]
    runs = here.parents[2] / "reciprocal_seam/runs"
    index = (runs / "manifest.json").read_bytes()
    assert sha256(index).hexdigest() == chart["run_index_sha256"]
    entry = next(
        r
        for r in json.loads(index)["runs"]
        if r["level"] == 4 and r["seed"] == 2026120113
    )
    path = runs / entry["archive"]
    assert (
        sha256(path.read_bytes()).hexdigest()
        == entry["archive_sha256"]
        == chart["archive_sha256"]
    )
    assert chart["holders"] == [288, 291, 290, 481, 483, 480]
    with np.load(path, allow_pickle=False) as a:
        peer, back, mouths = a["neighbors"], a["reverse"], a["mouths"]
        rows = a["primary_rows"]
    depth = np.ascontiguousarray(rows[:, 8:14]).view("<u2")
    pairs = []
    for (i, j), priority in zip(
        pairwise(chart["holders"]), chart["priorities"], strict=True
    ):
        (s,) = np.flatnonzero(peer[i] == j)
        t = back[i, s]
        assert peer[j, t] == i and back[j, t] == s
        assert (int(rows[i, 7]) >> s) & (int(rows[j, 7]) >> t) & 1
        assert depth[i, s] == depth[j, t] == priority > 0
        pairs.append((int(mouths[i, s]), int(mouths[j, t])))
    return pairs


def test_both_triangles_and_endpoint_polarity():
    edges = guide_pairs()
    assert edges == [(1, 2), (1, 2), (0, 3), (2, 1), (2, 0)]
    # Compare pass frequencies against the opposite filters, independently
    # checking the signs against the incidence of the original cell.
    p = np.array(port_service())[:4, :3, :3]
    prob = np.einsum("mij,pji->mp", p, p)
    opp = np.einsum("mij,pji->mp", p, p.conj())

    def close(x, y):
        np.testing.assert_allclose(x, y, atol=2e-13, rtol=0)

    close(p.conj(), p[::-1])
    close(opp, prob[:, ::-1])
    g = (prob - opp).real
    assert [e for e in CELL_SEAMS if max(e) < 4] == [(0, 1), (2, 3)]
    close(g[:2, :2], [[1, 1 / np.sqrt(5)], [1 / np.sqrt(5), 1]])
    close(g[2:], -g[:2][::-1])
    # Each displacement is one half of the outgoing minus incoming response.
    dif = np.array([(np.eye(4)[a] - np.eye(4)[b]) / 2 for a, b in edges])
    gram = dif @ g @ dif.T
    close(gram[1], -gram[3])
    assert np.linalg.matrix_rank(gram, tol=1e-12) == 2

    def areas_squared(d):
        m = d @ g @ d.T
        return (m.diagonal()[:-1] * m.diagonal()[1:] - m.diagonal(1) ** 2) / 4

    close(areas_squared(dif), [0, 1 / 5, 1 / 5, 1 / 20])
    # Read the incoming polarity backwards at 483 on the 481 -> 483 link.
    dif[3] = (np.eye(4)[2] + np.eye(4)[1]) / 2
    close(areas_squared(dif), [0, 1 / 5, 0, 0])
