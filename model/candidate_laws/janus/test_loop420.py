"""Recheck the transfer from four sampled hexagons to a single moving zero."""

from itertools import combinations
import json

import pytest

from .fields import loop420 as proof, winding as w

SAVED = json.loads(proof.RECORD.read_text())


@pytest.mark.parametrize("version", [7, 8, 9])
def test_interval(version):
    assert proof.certify_step(version) == SAVED["steps"][str(version)]


def test_overlays_and_chart():
    assert tuple(SAVED["loop"]) == proof.loop
    assert len(proof.overlay()) == 352
    for t, u, points in proof.overlay():
        for v in (t, u):
            for x in points:
                weights = proof.weights(v, x)
                for k in (0, 1):
                    assert (
                        sum(m * proof.V[j][k] for m, j in zip(weights, v, strict=True))
                        == x[k]
                    )
    assert len(tuple(combinations(proof.loop, 3))) == 20


def test_enclosures_and_flanks():
    data = proof.tables()
    assert [
        w.degree(tuple(proof.fold(data[v])[i] for i in proof.loop))
        for v in range(6, 12)
    ] == [1, -1, -1, -1, -1, 1]
    result = proof.locations()
    assert result == SAVED["locations"]
    assert result["horizontal"] * 100 > 9 * 8192
    assert min(result["squared"]) > 0
