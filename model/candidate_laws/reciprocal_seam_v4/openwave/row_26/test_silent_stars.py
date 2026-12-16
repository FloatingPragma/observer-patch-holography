"""Held camera coefficients, exact integer discrimination and the local visit probabilities."""

from itertools import product
import json

import numpy as np
import pytest

from . import silent_stars as s


def test_receipt_and_all_scores():
    saved = json.loads(s.OUT.read_text())
    result = s.report()
    for section in ("zero", "known", "Q_only"):
        for k in list(result[section]):
            if k == "miss" or k == "miss_five" or k == "hop_min":
                np.testing.assert_allclose(
                    result[section].pop(k), saved[section].pop(k), rtol=0, atol=1e-13
                )
    assert saved == result
    r = result
    assert len(r["silent"]) == 8
    assert r["zero"]["passive"] == 5227 and r["zero"]["resolved"] == 5941
    assert r["known"]["resolved"] == 3**11
    assert r["Q_only"]["neutral_keys"] == 5941 and r["Q_only"]["total_keys"] == 177077
    assert saved["zero"]["with_AB"] < 5941 and saved["zero"]["with_DL"] < 5941
    ids, reg = s.rt.inputs()
    for key, k, i, t in (("P2", "P", 1, 162), ("Q3", "Q", 2, 1458)):
        assert r[key] == [
            round(t * row[i] / reg["denominator"]) for row in reg["panels"][k]["held"]
        ]
    # The zero class consists of actual gradients, including double stars.
    edges, path, _ = s.channels()
    for name, q in result["silent"].items():
        centres = name if name != "zero" else ""
        potential = {c: -int(c in centres) for c in s.NAMES}
        assert list(q @ path) == [potential[u] - potential[v] for u, v in edges]
        assert sum((q @ path) ** 2) == 3 * len(centres)
    assert len(ids) == 11


def test_stopped_copies():
    for a, b in product((-4, -3, -1, 0, 1, 3, 4), repeat=2):
        assert s.decode_jump(39 * a + 2 * b) == (a, b)
    words = s.wordset()
    table, f, j, _ = s.features(words)
    # Verify every distinct active block against the registered visit, including the worst detuning.
    stocks = {-3: 5, 0: 0, 1: 1}
    for i, edge in enumerate(s.PAIRS):
        a, b = [s.NAMES.index(c) for c in edge]
        controls = np.column_stack([words[:, a], words[:, b], f[:, i], j[:, i]])
        for x, y, e, k in set(map(tuple, controls.tolist())):
            if not k:
                continue
            model = s.rt.Sector([(1, 2)], {1: stocks[x], 2: stocks[y]}, [e])
            assert model.fluxes[model.swaps[0, 0]][0] - e == k
            measured = abs(model.evolve(2)[model.swaps[0, 0]]) ** 2
            assert abs(s.hop(e, k) - measured) < 1e-12
    for n in (0, 124, 592, 13004, len(words) - 1):
        total, u, v, d = table[n]
        a, b = j[n]
        assert (
            s.decode(words, table, total, u, v, [u, u + 39 * a, u + 2 * b, u + d])
            == words[n].tolist()
        )
    with pytest.raises(ValueError, match="inconsistent"):
        s.decode(words, table, 0, 0, 0, [39, -39])
