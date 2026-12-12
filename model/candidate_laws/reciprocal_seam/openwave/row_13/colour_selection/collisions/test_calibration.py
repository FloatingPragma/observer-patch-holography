"""Independent five-level pulse, collision and common-frame checks."""

from itertools import combinations
import numpy as np
from scipy.linalg import expm
from model.candidate_laws.reciprocal_seam.particles.standard_model.quark_channels import (
    sheet,
    ANGLE,
)
from model.candidate_laws.reciprocal_seam.openwave.row_13.colour_selection.collisions import (
    calibration as c,
)


def readers():
    g = sheet()[0]
    H = (g - g.conj().transpose(0, 2, 1)) / (2j * np.sin(ANGLE))
    yield np.eye(3, dtype=complex)
    for k, word in enumerate(c.TANGENTS):
        T = np.eye(5, dtype=complex)
        for t, p in zip(word, c.PORTS, strict=True):
            T = expm(2j * np.arctan(t / 1e14) * H[p]) @ T
        assert abs(T[:3, 3:]).max() < 1e-13
        B = np.array(c.basis(k), complex)
        off = T[:3, :3] @ B
        assert np.linalg.norm(off - np.diag(np.diag(off))) < 2.5e-14
        yield T[:3, :3]


def test_certificate_and_cost():
    x = c.run()
    lengths = x["pulses_per_holder"]
    assert x["score_error"] == 36 * x["single_error"]
    assert x["pulses_total"] == sum(lengths) * 6
    assert x["pilot_inputs"] == 60 + 18
    assert x["pilot_pulses"] == 30 * sum(lengths) + 3 * sum(
        a + b for a, b in combinations(lengths, 2)
    )


def test_pairs():
    S = np.eye(9).reshape(3, 3, 3, 3).transpose(1, 0, 2, 3).reshape(9, 9)
    E = np.zeros((9, 9), complex)
    for t in readers():
        # Each pair transforms in the conjugate representation on odd outputs.
        for i in range(3):
            v = np.kron(t[i], t[i])
            E += np.outer(v, v.conj())
    assert np.linalg.norm(E - np.eye(9) - S) < 1e-12


def test_misalignment_and_reuse():
    X = list(readers())
    P = list(combinations(range(3), 2))

    def product(operators):
        return sum(
            abs(T[:, i]) ** 2 @ (abs(T[:, j]) ** 2) for T in operators for i, j in P
        )

    x = c.run()
    assert abs(product(X) - x["true_product"]) < 1e-12
    assert product([X[0]] * 4) == x["repeated_basis_product"]
    # A cyclic output relabel at one contact gives one collision per setting.
    assert x["mismatch"] == 4
    for i, j in P:
        assert abs(np.sum(abs(X[i] @ X[j].conj().T) ** 4) - 1) < 1e-12
