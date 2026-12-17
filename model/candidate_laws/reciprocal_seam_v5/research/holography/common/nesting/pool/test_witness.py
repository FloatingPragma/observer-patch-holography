"""Independent vectorized release and adversarial checks for the pool."""

import json

import numpy as np
import pytest
from model.candidate_laws.reciprocal_seam_v5.research.holography.common.nesting.pool import (
    search,
)
from model.candidate_laws.reciprocal_seam_v5.research.holography.common.nesting.pool import (
    witness as w,
)


def test_certificate():
    labels, full = search.columns(w.RADII)
    g = full.reshape(98, 7, -1)[:, :6].reshape(588, -1)
    cert = json.loads((w.HERE / "certificate.json").read_text())
    cert["seventh"] = json.loads((w.HERE / "outer.json").read_text())["proof"]
    verified = json.loads((w.HERE / "verified.json").read_text())
    assert set(map(tuple, labels)) == {q for q in w.settings() if not w.zero(q)}
    assert len(labels) == 508 and g.shape == (588, 508)
    weights = w.tickets(cert["mixed"])
    p = np.array([weights.get(tuple(t), 0) for t in labels]) / w.TICK
    expected = (
        np.array([row["increments_e12"][:6] for row in verified["rows"]]).flatten()
        / w.SCALE
    )
    assert np.max(abs(g @ p - expected)) < 3e-12
    assert min(g @ p) > 0.000354 and max(g.min(axis=0)) < 0
    for name in w.AUDITS:
        d, total, _ = w.dual(name, cert[name])
        mask = (
            labels[:, 2] == (name == "inside")
            if name in ("inside", "outside")
            else np.ones(len(labels), bool)
        )
        table = full if name == "seventh" else g
        dot = np.array(d).flatten() @ table[:, mask] / total
        assert max(dot) < 0
        assert (
            abs(
                max(dot)
                + verified["separation"][name]["strict_separation_e12"] / w.SCALE
            )
            < 3e-12
        )


def test_cert_controls():
    cert = json.loads((w.HERE / "certificate.json").read_text())
    with pytest.raises(AssertionError):
        w.tickets(cert["mixed"][:-1])
    with pytest.raises(AssertionError):
        w.tickets([[1118, 3, 1, 1, w.TICK]])
    with pytest.raises(AssertionError):
        w.dual("inside", {"y": [[1, -1]], "z": []})
    with pytest.raises(AssertionError):
        w.dual("same_total", {"y": [[1, 1]], "z": [1]})


def test_radial_link():
    m = [w.arb(i + 1) for i in range(7)]
    slopes = w.reconstruct(m)
    assert all((x - y).contains(0) for x, y in zip(m, w.knots(slopes), strict=True))
    zero = w.knots([w.arb(0)] * 7)
    assert all(q.contains(0) for q in zero)
    s = [w.arb(1)] * 7
    assert w.knots(s)[1] < 0
