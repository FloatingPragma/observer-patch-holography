"""Terminal signs from different phase conventions and a deliberately mismatched arm."""

import json
import numpy as np
from . import angular_meter as m


def test_both_receivers_and_unknown_phases():
    saved = json.loads(m.OUT.read_bytes())
    actual = m.report()
    for key, val in actual.items():
        if key in ("scope", "manifest_sha256", "sites"):
            assert val == saved[key]
        else:
            np.testing.assert_allclose(val, saved[key], rtol=0, atol=1e-12)
    k, h, d = m.operators()
    a, b, w = m.launch()
    vals, u = np.linalg.eigh(k)
    p = u[:, 2:] @ u[:, 2:].conj().T
    assert vals[2] > 0
    np.testing.assert_allclose(
        [np.linalg.norm(a), np.linalg.norm(b)], 1, rtol=0, atol=1e-14
    )
    np.testing.assert_allclose(
        (np.outer(a, b.conj()) + np.outer(b, a.conj())) * (w[2] - w[0]) / 2,
        d - w[1] * p,
        rtol=0,
        atol=1e-13,
    )
    for phases in ((1, 1, 1), (1j, 1, -1), (-1j, -1, 1j)):
        t = u @ np.diag([1, 1, *phases]) @ u.conj().T
        np.testing.assert_allclose(t.conj().T @ k @ t, k, atol=1e-14, rtol=0)
        signed = m.read(t @ a, t @ b)
        cd = signed[:, 2:4].sum(axis=1)
        truth = np.trace(d @ t.conj().T @ h @ t).real
        assert 0.058 < truth < 0.115
        assert abs(m.estimate(cd, w) - truth) < 1e-13
        assert (
            abs(
                m.estimate(
                    np.vdot(b, a).real - signed[:, [0, 1, 4, 5, 6, 7, 8]].sum(axis=1), w
                )
                - truth
            )
            < 1e-13
        )
    # One polarization reversed without recalibrating the reference.
    bad = m.read(a, -b)[:, 2:4].sum(axis=1)
    assert m.estimate(bad, w) < 0
    assert abs(bad[1] - saved["cd"][1]) > 0.016
