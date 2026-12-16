"""Check forward frequencies and enumerate all refinements by a second route."""

from collections import Counter
from fractions import Fraction
import json
import numpy as np
from . import eight_regions as er
from .test_bin_profile import replay


def test_derivatives():
    result = er.report()
    assert result == json.loads(er.OUT.read_text())
    base = er.bp.n.ID / 20
    keep = replay(base) > 0
    assert keep.sum() == 8
    rates = np.array([[float(Fraction(v)) for v in row] for row in result["rows"]])
    changes = er.bp.h.c.launch_directions()
    for i, x in enumerate(
        (changes["F"], changes["R"], *er.bp.blind.regional_null.directions())
    ):
        diff = (replay(base + x / 4096) - replay(base - x / 4096)) * 2048
        np.testing.assert_allclose(diff[keep], rates[:, i], rtol=0, atol=1e-12)
        assert np.max(abs(diff[~keep])) < 1e-12


def test_conditionals():
    # Forget labels by partitioning the *fine blocks* in every possible way.
    receipt = json.loads(er.OUT.read_text())
    dy = np.array([[float(Fraction(v)) for v in row] for row in receipt["rows"]])
    ps = {i: list(er.lp.partitions(i)) for i in range(1, 9)}
    weights = np.log(np.arange(1, 9))
    counts = Counter()
    for fine in ps[8]:
        scores = np.array([dy[list(g)].sum(axis=0) for g in fine])
        sizes = [len(g) for g in fine]
        raw = -weights[np.array(sizes) - 1] @ scores
        for p in ps[len(fine)]:
            ids = np.zeros(len(fine), int)
            for g in p:
                z = sum(sizes[i] for i in g)
                for i in g:
                    ids[i] = z - 1
            f, r, v, u = raw + weights[ids] @ scores
            counts["total"] += 1
            if abs(v) + abs(u) > 1e-9:
                continue
            counts["controls"] += 1
            if abs(f) + abs(r) < 1e-9:
                continue
            counts["nonzero"] += 1
            if f > 0 and r >= f / 2:
                counts["positive"] += 1
                np.testing.assert_allclose(
                    [f, r], 9 * np.log(2) / 16, rtol=0, atol=1e-12
                )
    assert counts == dict(total=167894, controls=5852, nonzero=206, positive=16)
    assert counts["positive"] == receipt["nonzero_conditional"]["positive total"]
    assert counts["controls"] == receipt["unchanged_on_both_controls"]
