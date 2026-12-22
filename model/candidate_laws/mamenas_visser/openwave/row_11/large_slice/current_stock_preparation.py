"""Herald the trace pair and approximate the determinant triple for the prepared port current."""

from fractions import Fraction
from itertools import permutations
import json

import numpy as np


def compare(wave, left, right, sign):
    """Keep the original unnormalized amplitude of a retained sharp SWAP sign."""
    return (wave + sign * wave.swapaxes(left, right)) / 2


def trace_pair():
    basis = np.eye(3)
    sources = [(basis[0] + 2j * basis[j]) / np.sqrt(5) for j in (1, 2)]
    # Material order L1, R1, L2, R2. Both conjugate pairs start separable.
    wave = np.einsum("i,j,k,l->ijkl", sources[0], sources[0].conj(), sources[1], sources[1].conj())
    for left, right in ((0, 1), (2, 3), (0, 2), (1, 3)):
        wave = compare(wave, left, right, 1)
    # Read L2 and R2 in the original axial preparation frame.
    result = wave[:, :, 0, 0]
    np.testing.assert_allclose(result, basis / 25, atol=2e-15, rtol=0)
    probability = Fraction(3, 625)
    np.testing.assert_allclose(np.vdot(result, result).real, float(probability), atol=2e-15)
    # With single-shot AA, BB and AB pilots an AB plus gives zero contrast
    # after clipping, for every possible pair of self signs.
    assert all(max(0, 2 * (0 - aa - bb)) == 0 for aa in (0, 1) for bb in (0, 1))
    return {
        "four_live_plus_signs_and_two_axial_reads_probability": str(probability),
        "conditional_trace_pair_fidelity": 1,
    }


def determinant_triple(bookings=8):
    if bookings < 1:
        raise ValueError("At least one antisymmetric comparison is required")
    wave = np.zeros((3, 3, 3))
    wave[0, 1, 2] = 1
    vacuum = np.zeros_like(wave)
    for p in permutations(range(3)):
        inversions = sum(p[i] > p[j] for i in range(3) for j in range(i + 1, 3))
        vacuum[p] = (-1) ** inversions / np.sqrt(6)
    # On three stocks Q12 Q23 Q12 = A3 + (Q12-A3)/4, where Q is the
    # minus-SWAP projector and A3 is the complete antisymmetrizer. This
    # identity and its reversed order give the residual for every length.
    columns = np.eye(27).reshape((3, 3, 3, 27))
    antisym = np.outer(vacuum.ravel(), vacuum.ravel())
    q, r = [compare(columns, i, i + 1, -1).reshape(27, 27) for i in (0, 1)]
    for a, b in ((q, r), (r, q)):
        np.testing.assert_allclose(a @ b @ a, antisym + (a - antisym) / 4, atol=2e-15, rtol=0)
    # A common, prepared twelve-element tetrahedral frame hides each
    # individual marginal from unkeyed pilots while fixing the determinant.
    keys = np.array(
        [
            np.roll(np.diag(s), k, axis=0)
            for s in ((1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1))
            for k in range(3)
        ]
    )
    for t in range(bookings):
        left = t % 2
        for axis in (left, left + 1):
            side = np.moveaxis(wave, axis, 0).reshape(3, 9)
            rho = (side @ side.T) / np.vdot(wave, wave)
            mixture = (keys @ rho @ keys.transpose(0, 2, 1)).mean(axis=0)
            np.testing.assert_allclose(mixture, np.eye(3) / 3, atol=2e-15, rtol=0)
        wave = compare(wave, left, left + 1, -1)
    determinant_weight = Fraction(1, 6)
    residual_weight = Fraction(1, 3 * 4 ** (bookings - 1))
    live = determinant_weight + residual_weight
    np.testing.assert_allclose(np.vdot(wave, wave), float(live), atol=2e-15, rtol=0)
    np.testing.assert_allclose(abs(np.vdot(vacuum, wave)) ** 2, float(determinant_weight), atol=2e-15)
    # Use a common random proper frame on the three initial stocks. SWAP
    # signs commute with that frame; after conditioning, each unkeyed
    # marginal is tracial. Fresh independent self-pilot pairs therefore give
    # two minuses with probability 1/9. On that word either cross sign gives
    # zero clipped contrast; no ordinary rotation perturbs the next test.
    readiness = Fraction(1, 9**bookings)
    return {
        "alternating_live_minus_bookings": bookings,
        "all_self_pilots_ready_probability": str(readiness),
        "all_live_minus_probability_given_ready": str(live),
        "admission_probability_per_original_start": str(readiness * live),
        "conditional_determinant_fidelity": str(determinant_weight / live),
        "conditional_infidelity": str(residual_weight / live),
    }


def run():
    return {"trace_pair": trace_pair(), "determinant_triple": determinant_triple()}


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
