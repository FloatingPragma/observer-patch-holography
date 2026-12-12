"""Check rank and signed phase by independent mode propagation for all spectators."""

from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations, product
import json
from pathlib import Path

import numpy as np
import pytest

from model.candidate_laws.reciprocal_seam.openwave.row_04.quantum_flight import launch
from model.candidate_laws.reciprocal_seam.openwave.row_13.uniform_release.measure import (
    opening_tree,
)
from model.candidate_laws.reciprocal_seam.openwave.row_13.coherent_exit.support import (
    source,
)

HERE = Path(__file__).resolve().parent
DATA = json.loads((HERE / "basis.json").read_bytes())
SITES = sorted(sum(DATA["layouts"][0]["groups"], []))


def test_inverse():
    pair = list(combinations(SITES, 2))
    B = np.array([[int(t in z) for z in pair] for t in SITES])

    def row(z):
        i, j, u, v = z
        x = np.array([(s == i) - (s == j) for s in SITES])
        y = np.array([(s == u) - (s == v) for s in SITES])
        return (np.outer(x, y) + np.outer(y, x))[np.triu_indices(9, 1)]

    A = np.array([row(z["pairs"]) for z in DATA["readings"]])
    assert np.linalg.matrix_rank(A) == 27 and np.linalg.matrix_rank(B) == 9
    assert not (A @ B.T).any()
    lift = np.linalg.pinv(A)
    np.testing.assert_allclose(lift @ A, np.eye(36) - np.linalg.pinv(B) @ B, atol=1e-12)
    all_rows = np.array(
        [row(x + y) for x, y in combinations(pair, 2) if set(x).isdisjoint(y)]
    )
    np.testing.assert_allclose(all_rows @ lift @ A, all_rows, atol=1e-12)
    counts = np.rint(all_rows @ lift).astype(int)
    assert np.array_equal(counts @ A, all_rows)
    # Mixed phases can wrap arbitrarily. Their integer products remain valid.
    phase = np.arange(36) ** 2 * 0.53125
    recovered = np.exp(1j * (counts @ np.angle(np.exp(1j * (A @ phase)))))
    np.testing.assert_allclose(
        recovered, np.exp(1j * (all_rows @ phase)), rtol=0, atol=1e-11
    )
    for matrix, key in [
        (lift, "canonical_gain"),
        (all_rows @ lift, "all_rectangles_gain"),
    ]:
        assert abs(abs(matrix).sum(axis=1).max() - float(F(DATA[key]))) < 1e-10
    target = pair.index((6, 7))
    h = np.array([float(F(r["M"])) for r in DATA["readings"]])
    assert abs((lift @ h)[target] - float(F(DATA["control"]["canonical_6_7"]))) < 1e-12
    for k, layout in enumerate(DATA["layouts"]):
        menu = np.array(
            [
                row(x + y)
                for g, t in combinations(layout["groups"], 2)
                for x, y in product(combinations(g, 2), combinations(t, 2))
            ]
        )
        assert np.linalg.matrix_rank(menu) == 12
        if not k:
            assert not menu[:, target].any()
    assert A[0, target] == 1


def inputs(f, graph):
    start = np.zeros(80)
    start[[0, 9]] = -3
    start[[3, 16, 7, 8, 6, 11]] = 1
    inc = np.array([[int(i == u) - int(i == v) for u, v in f.edges] for i in range(80)])
    g = opening_tree(graph)
    active = [i for i, x in enumerate(f.edges) if g.has_edge(*x)]
    tree = np.zeros((105, 80))
    tree[active, 1:] = np.linalg.inv(inc[1:, active])

    def load(key):
        raw = (HERE.parent / key).read_bytes()
        assert sha256(raw).hexdigest() == DATA["sha256"][key]
        return json.loads(raw)

    a = load("gradient_release/impulses.json")
    b = load("uniform_release/word.json")
    base = -(f.write @ tree @ start) * f.phase**10
    for t, slot in enumerate(a["impulses"]):
        base -= (f.write @ f.c @ (start[a["sites"]] @ np.array(slot))) * f.phase ** (
            10 + t
        )
    columns = (f.write @ tree).T * f.phase**10
    for t, slot in enumerate(b["post"]):
        columns[b["addresses"]] += (np.array(slot) @ f.c.T @ f.write.T) * f.phase ** (
            10 - t
        )
    return base, columns, np.linalg.pinv(inc)


@pytest.fixture(scope="module")
def setup():
    f, _ = launch.complete()
    src, g = source()
    assert src["sphere_sha256"] == DATA["archive_sha256"]
    return f, *inputs(f, g)


@pytest.mark.parametrize("layout", range(3))
def test_signals(setup, layout):
    f, base, columns, projection = setup
    record = DATA["layouts"][layout]
    positions = sum(record["groups"], [])
    branches = []
    for minority in range(3):
        for at in product(*record["groups"]):
            q = np.zeros(80)
            q[positions] = 1
            q[list(at)] = -3
            q[at[minority]] = 0
            branches.append(q)
    words = np.array(branches)
    work = ((words @ projection.T) ** 2).sum(axis=1) / 18
    alpha = base + words @ columns
    rad = (abs(alpha) ** 2) @ (2 * f.nu)
    assert abs((rad + work).mean() - record["work"]) < 1e-12
    assert 18 * rad.max() <= float(F(record["radius"])) ** 2 + 1e-12
    assert len(set(map(tuple, words))) == 81

    def locate(i, k, u):
        chosen = np.flatnonzero(
            (words[:, i] == -3) & (words[:, k] == -3) & (words[:, u] == 0)
        )
        assert len(chosen) == 1
        return chosen[0]

    for ix, r in enumerate(DATA["readings"]):
        if r["layout"] != layout:
            continue
        i, j, k, z = r["pairs"]
        (spectator,) = [s for s in record["groups"] if set(s).isdisjoint(r["pairs"])]
        kick = 4 * (columns[i] - columns[j])

        def pointer(a, b, t):
            x = alpha[a] * f.phase ** (10 + t)
            y = alpha[b] * f.phase ** (10 + t)
            phase = (
                np.vdot(x, kick).imag
                + np.vdot(y, x + kick).imag
                - t * (work[a] - work[b]) / 6
            )
            vis = np.exp(-(np.linalg.norm(x + kick - y) ** 2) / 2)
            assert vis >= DATA["visibility_lower"] / DATA["unit"]
            return vis * np.exp(1j * phase)

        for u in spectator:
            a, b, c, d = [locate(x, y, u) for y in (k, z) for x in (i, j)]
            np.testing.assert_allclose(alpha[b] - alpha[a], kick, atol=1e-13)
            phase = np.angle(
                pointer(a, b, 1)
                * pointer(c, d, 0)
                / (pointer(c, d, 1) * pointer(a, b, 0))
            )
            assert abs(phase - r["phase"]) < DATA["mode_phase_upper"] / DATA["unit"]
            # A local lower/upper indicator is a true pair alternative that
            # this choice of two lower labels cannot see.
            lower_upper = ((words[:, 6] == -3) & (words[:, 7] == 0)).astype(int)
            assert (
                lower_upper[a] - lower_upper[b] - lower_upper[c] + lower_upper[d] == 0
            )
            if ix == 0:
                penalty = 0.02 * words[:, 6] * words[:, 7]
                fee = (penalty[a] - penalty[b] - penalty[c] + penalty[d]) / 6
                assert abs(fee + float(F(DATA["control"]["phase_shift"]))) < 1e-14
                assert abs(phase - fee - DATA["control"]["with_interaction"]) < 2e-6
