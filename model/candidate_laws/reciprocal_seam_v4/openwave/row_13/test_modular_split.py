from itertools import product
import json
from math import log, prod, sqrt
import numpy as np
import pytest

from . import modular_split as m


def test_local_bounds_and_readings():
    rec = m.read()
    assert rec == json.loads(m.OUT.read_bytes())
    assert log(0.898 / 0.102) > 2 and log(0.939 / 0.061) < 3
    for side, row in rec["first_line_offset_zero"].items():
        assert row["from_variation"] > 0.67
        assert row["from_table"] == 0.784
        assert row["cmi_nats"] > 0.060
        assert row["phase_models"][0]["modular_nats"] > 0.29
        assert row["phase_models"][1]["modular_nats"] > 0.46
        lo, hi, _ = m.LIMITS[side]
        assert lo / 1000 < row["complete_copy"] - row["blank"] < hi / 1000
        with pytest.raises(AssertionError):
            m.certify([80000000] * 8, side)


@pytest.mark.parametrize("error", [0.0, 0.1, 0.5])
@pytest.mark.parametrize("phase", [0.0, 0.8, np.pi])
def test_readers(error, phase):
    # Explicit word amplitudes and symmetric interchange of the pointer inputs.
    Q = np.eye(2)
    one = np.sqrt([1 - error, error])
    a = np.kron(np.kron(one, one), one)
    b = np.exp(1j * phase) * a[::-1]
    psi = np.array([3, 4j]) / 5
    rho = np.outer(psi, psi.conj())
    out = np.zeros_like(rho)
    for pair in ((a, b), (b, a)):
        for x, y in zip(*pair, strict=True):
            gate = x * Q[:1].T @ Q[:1] + y * Q[1:].T @ Q[1:]
            out += gate @ rho @ gate.conj().T / 2
    s = abs(psi[1]) ** 2
    cmi, tv, overlap = m.three(s, error)
    lam = 1 - np.cos(phase) * overlap
    np.testing.assert_allclose(
        out, (1 - lam) * rho + lam * np.diag(np.diag(rho)), atol=1e-14
    )
    assert 1 - overlap - 1e-12 <= lam <= 1 + overlap + 1e-12
    assert lam + 1e-12 >= 1 - sqrt(1 - tv**2)
    if error in (0, 0.5):
        assert abs(cmi) < 1e-13
    else:
        # Compute conditional mutual information as a sum of log likelihood ratios.
        p = np.zeros((2, 2, 2))
        for w in product(range(2), repeat=3):
            for y, q in enumerate([1 - s, s]):
                p[w] += q * prod(1 - error if bit == y else error for bit in w)
        r = (
            p
            * p.sum(axis=(0, 2))[None, :, None]
            / (p.sum(axis=2)[:, :, None] * p.sum(axis=0)[None, :, :])
        )
        assert abs((p * np.log(r)).sum() - cmi) < 1e-13
        assert 0 < cmi <= tv * m.entropy([s, 1 - s])


def test_spurious_correlation():
    # A=C independent of the split and of B. No tag interaction is needed.
    s = 0.4
    abc = [0.25] * 4
    assert (
        abs(2 * m.entropy(abc) - m.entropy([0.5, 0.5]) - m.entropy(abc) - log(2))
        < 1e-15
    )
    assert abs(m.three(s, 0)[0]) < 1e-15
