"""Separate positivity proof and optional replay by another ring traversal."""

from fractions import Fraction
import json
from pathlib import Path
import sys

import numpy as np
import pytest

from . import certify as cert

DATA = json.loads((cert.HERE / "matrices.json").read_bytes())
ROOT = cert.HERE.parent.parent / "settlements"


def det(a):
    if len(a) == 1:
        return a[0][0]
    return sum(
        (-1) ** k * x * det([r[:k] + r[k + 1 :] for r in a[1:]])
        for k, x in enumerate(a[0])
    )


def test_certificate():
    # Sylvester's criterion never uses the dominance vectors.
    assert DATA["labels"] == [201, *range(280, 316)]
    assert DATA["denominator"] == (5 * 2**110) ** 2
    assert DATA["manifest"] == cert.listen.booking.digest(ROOT / "manifest.json")
    saved = json.loads((cert.HERE.parent / "scores.json").read_bytes())
    for arm in ("000", "100", "110"):
        assert DATA["receipts"][arm] == saved["receipts"]["pilot" + arm]
    for frame, factor in (("ring", 40), ("edge", 60)):
        g = np.array(DATA["matrices"][frame], dtype=object)
        for a in [g[0], *(g[1:] - factor * g[0])]:
            assert np.array_equal(a, a.T)
            assert all(det(a[:k, :k].tolist()) > 0 for k in range(1, 6))
        assert cert.margin(g, frame) > (20 if frame == "ring" else 435)
        # Uniform absolute error of one part in a million per input component.
        eps = Fraction(1, 1_000_000)
        slack = 3840 * (10 * eps + eps**2) * (factor + 1)
        assert slack * (5 if frame == "ring" else 11) < (8 if frame == "ring" else 26)
        # A static continuation fails this test.
        g[-1] = g[0]
        with pytest.raises(ValueError, match="dominance"):
            cert.margin(g, frame)


def test_integers():
    # Rounding before scaling would drop the low bit of this difference.
    x = np.array([1.0, 2.0**-110])
    assert list(cert.difference(x, -x[::-1])) == [2**110 + 1] * 2
    with pytest.raises(ValueError, match="scale"):
        cert.dyadic(2.0**-111)


def independent(pilot):
    """Check both matrices on all cuts from the alternative circulation walk."""
    arms = json.loads((ROOT / "manifest.json").read_bytes())["arms"]
    info, a, _ = cert.listen.receive(pilot, "000", arms["000"])
    _, b, _ = cert.listen.receive(pilot, "100", arms["100"])
    mesh = cert.listen.records.reader.layout(info)

    # Accumulate the Gram blocks one ring slot at a time.
    def subtract(x, y):
        scaled = (Fraction(float(x)) - Fraction(float(y))) * (1 << 110)
        assert scaled.denominator == 1
        return scaled.numerator

    difference = np.frompyfunc(subtract, 2, 1)
    for i, t in enumerate(DATA["labels"]):
        e = difference(a["close"][t - 1], b["close"][t - 1])
        q = difference(a["rate"][t], b["rate"][t])
        z = {frame: np.zeros((5, 5), dtype=object) for frame in ("ring", "edge")}
        for nodes, edges, rev in mesh.rings:
            size = edges.shape[1]
            for k in range(size):
                s = np.where(rev[:, k], -1, 1)
                val = e[edges[:, k]] * 5
                x, y, u, v = q[nodes].T * (30 // size)
                ring = np.stack([s * val, x, y, u, v])
                edge = np.stack([val, x, s * y, u, s * v])
                z["ring"] += ring @ ring.T
                z["edge"] += edge @ edge.T
        for frame, result in z.items():
            np.testing.assert_array_equal(result, DATA["matrices"][frame][i])


if __name__ == "__main__":
    independent(Path(sys.argv[1]))
    print("Both exact certificates reproduced on all 37 cuts.")
