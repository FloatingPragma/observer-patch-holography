import json
import numpy as np
import pytest
from . import cap_mix as c


def entropy(v):
    x = v[:-1, -1]
    conditional = v[:-1, :-1] - np.outer(x, x) / v[-1, -1]
    root = np.linalg.cholesky(conditional)
    vals = np.linalg.eigvalsh(1j * root.T @ c.symp(np.eye(len(root))) @ root)
    a = vals[len(root) // 2 :] - 0.5
    assert a.min() > 0
    return 0.5 * np.log(v[-1, -1]) + np.sum((1 + a) * np.log1p(a) - a * np.log(a))


def test_real_entropy_and_negative_direction():
    src, g, rad, z, w = c.chart_data()
    ref = json.loads(c.OUT.read_bytes())
    assert src == ref["source"]
    assert abs(ref["R_over_c"] - np.sqrt(2 / (w[:3] @ w[:3] / 3))) < 1e-9
    assert abs(ref["global_energy_slope"] - w @ (z * z) / 2) < 1e-10
    for row in ref["caps"]:
        ids = np.flatnonzero(rad < row["angle"])
        assert ids.tolist() == row["faces"]
        m = c.cap(g, ids)
        d = m @ z
        v = m @ m.T * 0.5
        u = np.outer(d, d)
        for h in (2e-6, 1e-6):
            measured = (entropy(v + h * u) - entropy(v - h * u)) / (2 * h)
            assert measured == pytest.approx(row["entropy_slope"], abs=1e-7, rel=0)
        central = 0.5 * u[-1, -1] / v[-1, -1]
        assert central == pytest.approx(row["central_slope"], abs=1e-10)
    j = c.symp(m) @ m.T
    gram = v + 0.5j * j
    boundary = 1 / np.vdot(d, np.linalg.solve(gram, d)).real
    assert abs(boundary - ref["negative_radius"]) < 1e-11
    assert np.linalg.eigvalsh(gram - 0.001 * u).min() > 0
    assert np.linalg.eigvalsh(gram - 0.002 * u).min() < 0
    p, b = c.lift(m, d)
    gen = np.outer(p, b) + np.outer(b, p)
    assert abs(w @ np.diag(-c.symp(gen.T).T)) < 1e-10
    for t, paid in zip(
        [-0.001, 0.001], ref["signed_cost_at_minus_plus_milli"], strict=True
    ):
        s = c.signed(p, b, t) + np.eye(len(z))
        identity = c.symp(np.eye(len(z)))
        assert np.linalg.norm(c.symp(s) @ s.T - identity) < 1e-9
        assert np.linalg.norm(m @ s @ s.T @ m.T / 2 - v - t * u) < 1e-10
        assert abs((w @ (np.diag(s @ s.T) - 1)) / 4 - paid) < 1e-10
