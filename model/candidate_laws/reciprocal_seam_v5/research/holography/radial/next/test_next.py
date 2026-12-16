"""Check the prediction, rank and non-identifiability claims independently."""

import json
import os
from collections import defaultdict
from fractions import Fraction
from pathlib import Path

import numpy as np
import pytest

from model.candidate_laws.reciprocal_seam_v5.dynamics import LOADS, STOCKS, Q, write
from model.candidate_laws.reciprocal_seam_v5.research.holography.radial.next.forecast import (
    HERE,
    alternatives,
    freeze,
    next_load,
    source,
)
from model.candidate_laws.reciprocal_seam_v5.research.holography.radial.next.score import (
    score,
)
from model.candidate_laws.reciprocal_seam_v5.research.holography.radial.wave import (
    angular_mesh,
    forward,
    profile36,
)


def test_conditional_paired_law():
    for a, b in STOCKS:
        x, y = LOADS[a], LOADS[b]
        q, r = Q[a], Q[b]
        terms = defaultdict(float)
        for t in write(a, b):
            assert LOADS[t.left] in next_load(x, y, q, r, t.flux)
            assert LOADS[t.right] in next_load(y, x, r, q, -t.flux)
            terms[t.flux] += abs(t.amplitude) ** 2
        support = alternatives([x], [y], r - q)
        assert sorted(terms) == support
        for j in support:
            assert terms[j] == pytest.approx(1 / len(support))


def test_two_pairs_and_free_angular_weights():
    result = json.loads((HERE / "held.json").read_bytes())
    pair = result["levels"]["8"]["normalized_test"]
    x, y = pair["terms"]
    assert np.array_equal(np.array(x["row"]) + 4 * np.array(y["row"]), [4, 12, 0, 0, 0])
    assert x["held_sum"] + 4 * y["held_sum"] == 4
    assert Fraction(pair["min_worst_pair_error"]) == Fraction(8, 5)
    # Vary all three normalized angular operators and both shallower links.
    for m in [(0, 0, 0), (1, 2, 3), (3, 1, 0)]:
        a = [Fraction(4 - i, 4) for i in m]
        r = [Fraction(i, 12) for i in m]
        for u, v in [(0, 1), (Fraction(1, 3), Fraction(1, 2))]:
            w = [sum(a), sum(r), u * u + v * v - 2, 0, 0]
            for i, j in [(0, 1), (0, 2), (1, 2)]:
                w[2] -= a[i] * a[j]
                w[3] -= a[i] * r[j] + a[j] * r[i]
                w[4] -= r[i] * r[j]
            assert (
                sum(
                    (Fraction(s, 4) + t) * p
                    for s, t, p in zip(x["row"], y["row"], w, strict=True)
                )
                == 3
            )


def test_free_deepest_feed():
    _, graph, _ = angular_mesh(1)
    y = np.zeros((3, len(graph)), dtype=int)
    y[0, 0] = 1
    y[1, 1] = 3
    x = y.copy()
    x[2, [3, 4]] = [-4, 4]
    for h in (2, 3):
        a = profile36(graph, x, h)
        b = profile36(graph, y, h)
        assert np.array_equal(a[:3], b[:3])
        assert np.array_equal(a[3] - b[3], 36 * h**3 * (x[2] - y[2]))
        assert np.array_equal(
            forward(graph, a, h) - forward(graph, b, h), 7776 * (x - y)
        )


@pytest.mark.skipif(
    "OPH_V5_OBSERVATIONS" not in os.environ, reason="requires the mounted observations"
)
def test_blinding_and_archive():
    root = Path(os.environ["OPH_V5_OBSERVATIONS"])
    actual = score(root)
    assert json.dumps(actual, indent=2) + "\n" == (HERE / "held.json").read_text()
    for level in (1, 8):
        base = source(root, level)
        pin, g, back, row, ranks, electric = base
        panel = freeze(base)
        # Poison the reserved columns at both ends, and every closing record.
        altered = row.copy()
        altered[:, :4] = 255
        altered[:, 14:] = 255
        z = electric.copy()
        z[:, 3:5] = -128
        z[:, 6:] = -128
        for pred in panel["targets"]:
            i, s, j, t = pred["pair"]
            altered[i, 4 + s] = altered[j, 4 + t] = 255
            z[i, s] = z[j, t] = -128
        assert freeze((pin, g, back, altered, ranks, z)) == panel
