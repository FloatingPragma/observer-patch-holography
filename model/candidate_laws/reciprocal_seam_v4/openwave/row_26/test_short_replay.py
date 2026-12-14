"""End-to-end, label, and readout controls for the two-count matches."""

import json
import numpy as np
from . import mechanical_wall as w, short_echo as s


def test_receipt_and_independent_scores():
    receipt = s.read()
    assert receipt == json.loads(s.OUT.read_bytes())
    for k, z in w.launches():
        raw = receipt["rows"][k]
        a, b, c, d, early, early2 = np.array(raw["hits"]) / s.UNIT
        assert early == early2 == 1 / 3
        if k == "unmoved_marker_at_288":
            assert d != b
            assert raw["rates"][-1] < 0
            continue
        assert d == b
        p = 1 - 2 * w.SAME @ w.terminal(z)
        np.testing.assert_allclose(s.decode([a, b, c]), p[:3], atol=1e-13, rtol=0)
        q = 10 * p[0] + 4 * p[1] + 2 * p[2]
        np.testing.assert_allclose(w.score(z), q, atol=1e-13, rtol=0)
        np.testing.assert_allclose(
            16 * a + 32 * b + 16 * c - 80 / 3, q, atol=1e-13, rtol=0
        )
    x, y, z = np.array(receipt["rows"]["inner"]["regions_from_dephased"]) / s.UNIT
    assert 2 * (y - x) / 3 == 2 * (z - y) / 5 == 4


def test_change_only_the_colour_reference():
    d = json.loads(s.OUT.read_bytes())
    p = d["rows"]
    assert p["inner"] == p["interchanged"] == p["third"]
    assert p["even_inner"] == p["diluted_three"]
    assert d["xy_change_at_288"] == dict(
        inner=[-54, 54], interchanged=[-54, -54], third=[-27, 27]
    )
    # A common arbitrary unitary, not restricted to permutations.
    rng = np.random.default_rng(453)
    u, _ = np.linalg.qr(rng.normal(size=(3, 3)) + 1j * rng.normal(size=(3, 3)))
    z = dict(w.launches())["three"].reshape((3,) * 6 + (-1,))
    for j in range(6):
        z = np.moveaxis(np.tensordot(u, z, axes=([1], [j])), 0, j)
    assert s.pack(s.observe(z.reshape(729, -1))) == p["three"]["hits"]
