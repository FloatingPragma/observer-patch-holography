import numpy as np
import pytest

from ..particle_hole.__main__ import SOURCE, branches
from . import collision_algebra as ca


def channel(operators, state):
    return sum(k @ state @ k.conj().T for k in operators)


def test_complete_native_menu_and_dimensions():
    result = ca.run()
    assert result["ranks"] == [[6, 9, 6], [3, 9, 3]]
    assert result["recoverable_hermitian_dimension"] == 252
    assert result["input_hermitian_dimension"] == 1296
    assert len(result["directed_offers"]) == 60
    assert max(r["largest_entry_residual"] for r in result["directed_offers"]) < ca.TOL


def test_recovery_with_an_entangled_reference():
    reference = np.eye(2)
    rng = np.random.default_rng(814701)
    amplitudes = rng.standard_normal((36, 2)) + 1j * rng.standard_normal((36, 2))
    assert np.linalg.matrix_rank(amplitudes) == 2
    ray = amplitudes.ravel() / np.linalg.norm(amplitudes)
    initial = np.outer(ray, ray.conj())
    pinched = channel([np.kron(b, reference) for b in ca.blocks().values()], initial)
    edge = (0, 5)
    recovered = np.zeros_like(initial)
    for sign, native in zip(ca.SIGNS, branches(edge), strict=True):
        joint = [np.kron(k, reference) for k in native]
        delivered = channel(joint, initial)
        np.testing.assert_allclose(delivered, channel(joint, pinched), atol=2e-14, rtol=0)
        decoded = [np.kron(k, reference) for k in ca.recovery(edge, sign)]
        recovered += channel(decoded, delivered)
    np.testing.assert_allclose(recovered, pinched, atol=2e-14, rtol=0)


def test_exchange_even_coherence_lost_between_distinct_mark_counts():
    # An equal clear-clear pair and an equal marked-marked pair both have
    # positive SWAP sign. A phase-sensitive energy effect distinguishes their
    # coherent sum and difference until the endpoint sectors are committed.
    clear, marked = ca.IDENTITY[:, 0], ca.IDENTITY[:, 21]
    rays = [(clear + s * marked) / np.sqrt(2) for s in ca.SIGNS]
    plus, minus = [np.outer(v, v) for v in rays]
    np.testing.assert_allclose(ca.SWAP @ plus @ ca.SWAP, plus)
    np.testing.assert_allclose([np.trace(plus @ x) for x in (plus, minus)], [1, 0], atol=2e-15)
    for sign, native in zip(ca.SIGNS, branches(SOURCE), strict=True):
        np.testing.assert_allclose(channel(native, plus), channel(native, minus), atol=2e-15)
        # Omitting the endpoint sector commitments preserves coherence between
        # counts. Undo the reversible product turn and retain the same sign.
        keep = (ca.IDENTITY + sign * ca.SWAP) / 2
        np.testing.assert_allclose([np.trace(plus @ keep @ x @ keep) for x in (plus, minus)],
                                   [1 if sign == 1 else 0, 0], atol=2e-15)


def test_independent_kraus_phases_preserve_the_channel_but_scaling_changes_it():
    native = branches(SOURCE)
    rephased = [[np.exp(1j * (4 * y + n)) * k for n, k in enumerate(operators)]
                for y, operators in enumerate(native)]
    assert ca.verify_contact(SOURCE, rephased) < ca.TOL
    rephased[0][0] *= 0.9
    with pytest.raises(ArithmeticError, match="factorization"):
        ca.verify_contact(SOURCE, rephased)


def test_wrong_normalized_delivery_or_missing_sign_rejected():
    native = branches(SOURCE)
    bad = [k.copy() for k in native[0]]
    # Undeclared unitary on the output keeps every sign probability and sector
    # population. It changes phase within the delivered clear-clear block.
    bad[0][0] *= -1
    for k, original in zip(bad, native[0], strict=True):
        np.testing.assert_allclose(k.conj().T @ k, original.conj().T @ original, atol=2e-15)
    with pytest.raises(ArithmeticError, match="factorization"):
        ca.verify_contact(SOURCE, [bad, native[1]])
    with pytest.raises(ValueError, match="Both retained signs"):
        ca.verify_contact(SOURCE, [native[0]])
