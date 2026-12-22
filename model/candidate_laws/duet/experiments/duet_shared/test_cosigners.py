"""Cross-check the source contrasts by full receiver matrices."""

from hashlib import sha256
from itertools import combinations
from math import exp
import gzip
import json

import numpy as np
import pytest
from sympy import Matrix

from . import cosigners, outside, rim_field, rim_report


def test_recovery_with_named_sides():
    w = cosigners.certificate()
    edges = outside.links()
    # Restrict the full solve independently of the integer recurrence.
    ids = [outside.PAIRS.index(e) for e in edges]
    for z in (exp(-1 / 32), 1.0):
        h, b = rim_field.system(z)
        for t in (0.0, 0.2, 1.0, 12.0):
            r = np.linalg.inv(h + t * np.eye(190))
            listener = (r @ b)[ids]
            joint = 2 * z * r[np.ix_(ids, ids)]
            np.testing.assert_allclose(listener.T @ w, 0, atol=2e-13)
            factor = (w[:, 0] @ joint @ w[:, 0]) / (w[:, 0] @ w[:, 0])
            np.testing.assert_allclose(joint @ w, factor * w, atol=2e-13)
            if t == 0:
                assert factor == pytest.approx(1039 * z / (1911 + 1039 * z), abs=1e-12)
        # Receiver identity alone has only twenty rows. Two
        # evaluations already see 25 directions to numerical precision.
        responses = np.stack(
            [np.linalg.solve(h + t * np.eye(190), b)[ids] for t in (0.0, 1.0)]
        )
        assert np.linalg.matrix_rank(responses[0], tol=1e-10) == 20
        assert np.linalg.matrix_rank(np.column_stack(responses), tol=1e-10) == 25

    # Both endpoints of every named side have to be in the set.
    eligible = 0
    for homes in combinations(range(20), 5):
        active = set(homes)
        rows = [i for i, (a, b) in enumerate(edges) if a in active and b in active]
        if len(rows) >= 5:
            eligible += 1
            assert Matrix(w[rows]).rank() == 4
    assert eligible == 12
    assert len(set().union(*cosigners.SIDES)) == 6


def test_second_signature():
    data = cosigners.SENDERS.read_bytes()
    assert (
        sha256(data).hexdigest()
        == "39a6d3ff1a77b0520d52c9823b5ebcac23974ddc82b21085f1e5f84b22747bbd"
    )
    senders = json.loads(data)
    panels, _ = rim_report.unpack(gzip.decompress(rim_report.PAGES.read_bytes()))
    assert len(senders) == 6144
    score = cosigners.score(panels, senders)
    assert score["duet"]["counts"] == [105, 307, 350]
    assert score["duet_shared"]["counts"] == [94, 263, 343]
    for r in score.values():
        assert abs(r["mean"] - r["prediction"]) < r["radius"] < r["mean"]
    with pytest.raises(ValueError):
        cosigners.score(panels, senders[:-1])
    senders[0] = panels["ring"]["records"][0][2]
    with pytest.raises(AssertionError):
        cosigners.score(panels, senders)
