"""Check the physical instrument independently of its simulated receipts."""

import numpy as np

from . import instrument as s


def test_complete_equal_label_operator_and_product_bound():
    rng = np.random.default_rng(124)
    frame = np.linalg.qr(rng.normal(size=(3, 3)))[0]
    coincidence = np.zeros((9, 9), dtype=complex)
    for basis in s.common_bases(frame):
        np.testing.assert_allclose(basis.conj().T @ basis, np.eye(3), atol=1e-13)
        for column in basis.T:
            coincidence += s.ray(np.kron(column, column))
    np.testing.assert_allclose(coincidence, np.eye(9) + s.SWAP, atol=1e-13)
    for _ in range(8):
        a, b = rng.normal(size=(2, 3)) + 1j * rng.normal(size=(2, 3))
        a /= np.linalg.norm(a)
        b /= np.linalg.norm(b)
        p = 1 - np.vdot(np.kron(a, b), coincidence @ np.kron(a, b)).real / 2
        np.testing.assert_allclose(p, (1 - abs(np.vdot(a, b))**2) / 2)
        assert p <= 0.5 + 1e-14


def test_unconditional_remote_control_and_booking_signs():
    odd = s.preparation("odd", None, np.eye(3))
    even = s.preparation("even", None, np.eye(3))
    bases = s.common_bases(np.eye(3))
    _, gates = s.turns([1, 5, 4, 3])
    seen = {}
    for source, label in ((odd, "odd"), (even, "even")):
        for arm in ("common", "cross", "routed"):
            probs = s.tables(s.branches(source, gates, arm), bases, arm)
            for probe in ("AB", "BC", "CD"):
                seen[label, arm, probe] = np.array(probs[probe])
            np.testing.assert_allclose(np.array(probs["CD"]).reshape(4, -1).sum(axis=1), 1)
    for probe in ("BC", "CD"):
        np.testing.assert_allclose(seen["odd", "cross", probe], seen["even", "cross", probe], atol=1e-13)
    for label in ("odd", "even"):
        np.testing.assert_allclose(seen[label, "cross", "AB"], seen[label, "routed", "CD"])
    same = np.trace(seen["odd", "common", "AB"], axis1=-2, axis2=-1)
    np.testing.assert_allclose(same, 0, atol=1e-13)
    mixed = s.marginals(odd)[0]
    probs = s.sign_law(mixed, mixed)
    np.testing.assert_allclose(probs[s.FIRES].sum(), .25 * (1 - .25**2))
    assert not s.fired((1, 1, 1))


def test_support_does_not_mix_on_a_product_turn():
    """On three qutrits a changed centered AB term is orthogonal to BC."""
    _, (u, _) = s.turns([1, 5, 4, 3])
    f = s.SWAP - np.eye(9) / 3
    one_end = np.kron(s.ID, u)
    change = one_end.conj().T @ f @ one_end - f
    np.testing.assert_allclose(np.vdot(change, change).real,
                               2 * (9 - abs(np.trace(u))**2), atol=1e-12)
    assert np.linalg.norm(change) > 1
    np.testing.assert_allclose(np.vdot(np.kron(change, s.ID), np.kron(s.ID, f)), 0, atol=1e-12)
    shared = np.kron(u, u)
    np.testing.assert_allclose(shared.conj().T @ s.SWAP @ shared, s.SWAP, atol=1e-13)
