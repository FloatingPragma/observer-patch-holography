"""Cross-check the two observers by direct reconstruction in every layout."""

import json
from fractions import Fraction as Q
from itertools import combinations, islice
from math import lcm

import numpy as np
import sympy as sp
from model.candidate_laws.reciprocal_seam.openwave.row_02.light_balance.support import (
    pair as p,
)

DATA = json.loads(p.OUT.read_text())


def test_all_layouts():
    assert p.run() == DATA
    assert [x["both"] for x in DATA["panels"]] == [0] * 5
    assert min(Q(x["shortfall"]) for x in DATA["panels"]) == Q(1, 63)
    a = 1553752000
    assert DATA["excluding_pairs"] == [
        [a + x, a + y] for x, y in [(664, 999), (996, 999), (999, 1016)]
    ]


def test_sign_first():
    all_cases = json.loads(p.d.OUT.read_text())
    known = np.array(list(DATA["reference"].values()))
    common = list(map(int, DATA["reference"]))
    combined = np.zeros((13, 13), dtype=np.int64)
    for chart, row in zip(all_cases["charts"], DATA["panels"], strict=True):
        labels = sorted(set(sum(chart["faces"], [])))
        slots = [labels.index(k) for k in common]
        edges = [(i, j) for i, j, _ in chart["links"]]
        ring = [list(zip(f, f[1:] + f[:1], strict=True)) for f in chart["faces"]]
        cuts = [[int(x == i) - int(x == j) for i, j in edges] for x in labels]
        eq = sp.Matrix(
            cuts[:-1] + [[int(e in f) - int(e[::-1] in f) for e in edges] for f in ring]
        )
        solve = eq.inv()[:, : len(labels) - 1]
        scale = lcm(*(int(x.q) for x in solve))
        basis = np.array(solve * scale, dtype=np.int64).T
        assert len(edges) * (12 * int(np.max(abs(basis)))) ** 2 < 2**63
        a, b = [labels.index(DATA[k]) for k in ["source", "second"]]
        cap = Q(row["remaining"]) * 36 * scale**2
        remaining = range(len(labels))

        def words():
            for minus in combinations(remaining, 2):
                for plus in combinations([i for i in remaining if i not in minus], 6):
                    yield (*minus, *plus)

        stream = words()
        count = passed = 0
        best = None
        while rows := list(islice(stream, 8192)):
            where = np.array(rows)
            charges = np.zeros((len(rows), len(labels)), dtype=np.int64)
            np.put_along_axis(charges, where[:, :2], -3, axis=1)
            np.put_along_axis(charges, where[:, 2:], 1, axis=1)
            costs = np.sum((charges[:, :-1] @ basis) ** 2, axis=1)
            fits = costs <= cap.numerator // cap.denominator
            matches = (charges[fits][:, slots] == known).astype(np.int64)
            combined += matches.T @ matches
            count += len(rows)
            passed += int(fits.sum())
            directed = costs[(charges[:, a] == 0) & (charges[:, b] == -3)]
            if directed.size:
                value = int(directed.min())
                best = value if best is None else min(value, best)
        assert (count, passed) == (row["placements"], row["within_budget"])
        assert Q(best, 36 * scale**2) == Q(row["minimum"])
    assert combined.diagonal().tolist() == DATA["accepting_one"]
    assert [
        [x, y]
        for i, x in enumerate(common)
        for j, y in enumerate(common)
        if i < j and combined[i, j] == 0
    ] == DATA["excluding_pairs"]
