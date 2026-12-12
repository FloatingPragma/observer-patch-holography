"""Cross-check with vacuum covariance, contact guards and grounded cuts."""

from itertools import combinations
import json
from math import exp, log, sqrt

import numpy as np
import sympy as sp

from model.candidate_laws.reciprocal_seam.openwave.row_02.light_balance.support.fringe import (
    work as w,
)

DATA = json.loads(w.OUT.read_text())
CHARTS = json.loads(w.f.b.support.OUT.read_text())["charts"]


def test_work_from_incoming_vacuum_covariance():
    assert json.loads(json.dumps(w.run())) == DATA
    for idx, names in [
        (0, ("H", "B", "other_lower_moved")),
        (3, ("balanced", "added_loop")),
    ]:
        chart = CHARTS[idx]
        links, m = w.f.phase.incidence(chart["faces"])
        # On an initial energy eigenvector use the shifted field operator.
        # Take its covariance by seam SVD without return counts or number cutoff.
        u, s, _ = np.linalg.svd(np.array(m, dtype=float), full_matrices=False)
        omega = s * np.sqrt(1 - s * s / 36)
        for name in names:
            x = w.B if name == "B" else w.H
            i = links.index((w.A, x))
            projected = u[i, :] ** 2 / 4
            var = projected @ omega
            row = DATA["cases"][name]
            assert abs(var - row["variance"]) < 1e-9
            assert abs(sqrt(var) - row["deviation"]) < 1e-9
            if name == "balanced":
                assert abs(projected.sum() - 79 / 1092) < 1e-13
                assert abs(exp(-sum(projected / omega)) - 0.969690748877) < 1e-11
                assert row["mean"] == 0 and row["rates"][0][1] == 0.5
                assert row["rates"][1][1] > 0.508
            elif name == "added_loop":
                assert abs(row["mean"] - 1 / 1638) < 1e-10
            else:
                assert (
                    abs(
                        row["mean"]
                        - dict(H=-1 / 84, B=3 / 28, other_lower_moved=11 / 84)[name]
                    )
                    < 1e-10
                )
    assert w.read([[1, 0.5], [1, 0.5]]) == (0, 0)


def test_aperture_and_order_constraints():
    for idx, chart in enumerate(CHARTS):
        edges = [(x, y) for x, y, _ in chart["links"]]
        sites = sorted(set(sum(chart["faces"], [])))
        cut = sp.Matrix(
            [[int(i == a) - int(i == b) for a, b in edges] for i in sites[:-1]]
        )
        j = edges.index((w.A, w.H))
        response = list((cut * cut.T).inv() * cut[:, j]) + [sp.Integer(0)]
        den = sp.ilcm(*(v.q for v in response))
        assert den == [7, 7, 1141, 546, 1141][idx]
        if den % 2:
            continue
        u = dict(zip(sites, [int(den * v) for v in response], strict=True))
        free = set(sites) - {w.A, w.B, w.H, w.f.b.STORE}
        patterns = []
        for lower in free:
            for colours in combinations(sorted(free - {lower}), 6):
                if 1553752996 not in (*colours, lower):
                    continue
                if (
                    sum(u[i] for i in colours) - 3 * (u[w.A] + u[lower])
                    == -3 * den // 2
                ):
                    patterns.append((lower, set(colours)))
        assert len(patterns) == 4
        original = {w.OFFSET + i for i in (644, 666, 691, 996, 998, 1016)}

        def diffs(entry):
            y, C = entry
            return sum(
                (int(i in original) - 3 * (i == w.f.OTHER))
                != (int(i in C) - 3 * (i == y))
                for i in free
            )

        best = min(map(diffs, patterns))
        labels = {int(k): v for k, v in DATA["balanced"]["labels"].items()}
        assert best == 4 and [p for p in patterns if diffs(p) == best] == [
            (w.OFFSET + 996, {i for i in sites if labels[i] in (1, 2, 3)})
        ]
        assert len(w.repair_terms(labels[w.A], labels[1553752996])) == 1
        outcomes = w.repair_terms(labels[w.A], labels[w.H])
        assert len(outcomes) == 4
        for t in outcomes:
            after = {**labels, w.A: t.left, w.H: t.right}
            assert all(len(w.repair_terms(after[a], after[b])) == 1 for a, b in edges)


def test_gibbs_check():
    p = json.loads((w.OUT.parent.parent / "medium/readings.json").read_text())[
        "joint_opening"
    ]
    assert set(p) == {"lower_at_A_vacuum", "lower_at_H_vacuum", "radiation"}
    ratio = p["lower_at_H_vacuum"] / p["lower_at_A_vacuum"]
    assert abs(12 * log(ratio) + 36 / (7 * sqrt(203))) < 1e-11
    assert abs(p["lower_at_H_vacuum"] + p["radiation"] - 0.5) < 1e-13
