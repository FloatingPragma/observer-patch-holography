"""Replay, independent binary rank, real-space pulse and control checks."""

import json
from math import sin

import numpy as np

from model.candidate_laws.reciprocal_seam.openwave.row_14.independent_offset import (
    study as s,
)

DATA = json.loads((s.HERE / "result.json").read_text())


def test_replay():
    assert s.run() == DATA


def test_rank_and_absolute_anchors():
    # Independent bit elimination of the actual word changes. A full binary
    # minor proves a nonzero integer determinant (and hence real rank).
    g = s.chart()[1].graph
    edges = sorted(tuple(sorted(e)) for e in g.edges)

    def mask(x):
        word = sum(1 << (5 * i + v - 1) for i, v in enumerate(x) if v)
        for r, (i, j) in enumerate(edges):
            if x[i] and x[j]:
                word |= 1 << (400 + 25 * r + 5 * (x[i] - 1) + x[j] - 1)
        return word

    pivots = {}

    def insert(x):
        while x:
            k = x.bit_length() - 1
            if k not in pivots:
                pivots[k] = x
                return
            x ^= pivots[k]

    for i, j, x in s.basis(g):
        assert sorted(x) == [0] * 70 + [1, 1, 2, 2, 3, 3, 4, 4, 5, 5]
        assert g.has_edge(i, j) and not x[j] and x[i]
        a = mask(x)
        x[i], x[j] = x[j], x[i]
        insert(a ^ mask(x))
    assert len(pivots) == 3020
    for word in [[4], [1, 1, 1, 5], [2, 2, 2, 5], [3, 3, 3, 5]]:
        insert(mask(word + [0] * (80 - len(word))))
    assert len(pivots) == 3024


def test_unnormalized_signs():
    t, c, a, d, *_ = s.src.prior.loc.src.chart(1)
    # Use the edge-space curl operator. One wait gives the bare sudden
    # quadratic phase. Compare both signs without using the mode amplitudes.
    c = c.toarray()
    lam, u = np.linalg.eigh((c / a) @ c.T)
    visible = lam > 1e-8
    roots = lam[visible]
    q = np.array([0, 1, 1, 1, 0, -3])
    for test, delta in zip(
        DATA["probes"],
        [[0, 0, -0.05, 0, 0], [0] * 5, [0, -0.05, -0.05, 0, 0]],
        strict=True,
    ):
        labels = np.zeros(80, int)
        for i, v in test["occupied"]:
            labels[i] = v
        e = np.linalg.lstsq(d.toarray(), q[labels], rcond=None)[0]
        route = test["path"]
        J = np.zeros(105)
        for i, j in zip(route, route[1:]):
            J[t.seams.index(tuple(sorted([i, j])))] = 3 * (1 if i < j else -1)
        v = np.exp(
            -sum((u[:, visible].T @ J) ** 2 * np.sqrt(roots / (1 - roots / 36))) / 648
        )
        sudden = ((e + J) @ (e + J) - e @ e) / 18
        label = labels.copy()
        i, j = route[0], route[-1]
        label[i], label[j] = label[j], label[i]
        grad = np.linalg.lstsq(d.toarray(), q[label], rcond=None)[0]
        assert abs(test["stationary"] - (grad @ grad - e @ e) / 18) < 1e-9
        assert abs(test["sudden"] - sudden) < 1e-9
        z = v * np.exp(1j * (np.array(delta) - sudden) / 6)
        assert max(abs(z - np.array(test["signs"]) @ [1, 1j])) < 1e-9
        assert abs(min(test["inferred"]) - min(delta)) < 1e-9


def test_all_colour_words_and_control_blindness():
    # The probes preserve the entire incident label environment of the two
    # endpoints, up to the C1/C2/C3 degeneracy. All 48 signed terms agree.
    g = s.chart()[1].graph
    for layout, dest in zip((s.src.MAIN, s.src.REVERSE), DATA["targets"], strict=True):
        (a, b, x, y), pairs = layout
        for w in s.src.colours.DET:
            for i in [a, x]:
                words = []
                for j in [b, y]:
                    state = dict(zip(sum(pairs, ()), w, strict=True))
                    state.update({k: 5 if k in (i, j) else 4 for k in (a, b, x, y)})
                    adj = {
                        h
                        for p in (b, y)
                        for h in g[p]
                        if h not in (b, y) and h in state
                    }
                    assert adj == ({52} if b == 56 else {53})
                    assert sum(s.Q[v] for v in state.values()) == 0
                    words.append(
                        -0.05
                        * (
                            int(state.get(56) == 5 and 1 <= state.get(52, 0) <= 3)
                            + int(state.get(40) == 5)
                        )
                    )
                assert words[0] == words[1]
        for row in dest["rows"]:
            assert min(row["stationary"] + np.array(row["nine_milli"]) / 1000) < 0
            assert max(row["stationary"] + np.array(row["nine_milli"]) / 1000) > 0
    for item in DATA["drive"]:
        assert abs(item["external"] - sin(item["offset"] / 6)) < 1e-9
        assert item["balanced"] == 0
