"""Direct interventions with both replies and the two distinct delays."""

from itertools import product
import json
import numpy as np
from scipy.linalg import expm, toeplitz

from . import shear_reply as m


def test_sharp_control():
    src = m.src
    v = np.linalg.cholesky(toeplitz(src.s.ordered(src.s.apparatus(2 * src.H)))).conj().T
    b = v @ src.envelope().T
    b /= np.linalg.norm(b, axis=0)
    y = np.eye(len(v) + 1, dtype=complex)

    def operator(n):
        j = np.zeros_like(y)
        j[1:, 0], j[0, 1:] = v[:, n], v[:, n].conj()
        return expm(1j * m.ANGLE * j)

    g = operator(m.EARLY)
    f = operator(m.EARLY + 1)
    h = np.kron(f, f)
    sin_f = (f - f.conj().T) / (2j)
    pooled, independent = [], []
    for arm, xi in product(m.SIGNS, repeat=2):
        p = corr = 0.0
        for i, sign, r in product((0, 1), m.SIGNS, m.SIGNS):
            # Use the original assignment of the hidden sign on both sources.
            sx, sy = (sign, arm * sign) if not i else (-arm * sign, sign)
            a = np.r_[1, -1j * sx * b[:, i]] / np.sqrt(2)
            d = np.r_[1, -1j * sy * b[:, 1 - i]] / np.sqrt(2)
            live = (y - 1j * xi * r * g) @ a / 2
            if r == -1:
                live = g.conj().T @ live
            state = np.kron(live, d)
            p += np.linalg.norm((state + h @ state) / 2) ** 2 / 4
            corr -= (np.vdot(live, sin_f @ live) * np.vdot(d, sin_f @ d)).real / 4
        pooled.append(p)
        independent.append(corr)
    row = m.report()["rows"][0]
    np.testing.assert_allclose(pooled, row["probabilities"], atol=2e-14, rtol=0)
    assert abs(np.dot(independent, [1, -1, -1, 1]) - row["contrast"]) < 2e-14


def test_gain_and_limit():
    report = m.report()
    saved = json.loads(m.OUT.read_text())
    v, b = m.setup()
    means = m.src.response()[0]
    for row, old in zip(report["rows"], saved["rows"], strict=True):
        for field in old:
            np.testing.assert_allclose(row[field], old[field], atol=4e-11, rtol=0)
        assert abs(row["no_feedback"]) < 2e-13
        np.testing.assert_allclose(row["x_only"][:2], row["x_only"][2:], atol=1e-13)
        a = np.sqrt(row["copies"])
        angle = np.arcsin(1 / a) / 2
        gains = a * np.sin(2 * angle) * (b.T @ v.conj()).imag
        np.testing.assert_allclose(gains, means, atol=3e-14, rtol=0)
    rows = report["rows"]
    assert rows[0]["contrast"] > 0.00121 and rows[1]["contrast"] < -0.000207
    assert rows[0]["lag_two"] > 0.003 and abs(rows[-1]["lag_two"]) < 2.3e-7
    value, zero = report["gaussian"]
    np.testing.assert_allclose(report["gaussian"], saved["gaussian"], atol=2e-14)
    assert -0.000144 < value < -0.000143 and abs(zero) < 1e-14
    assert abs(rows[-1]["contrast"] - value) < 3e-7
