"""Calibration bound on the distinguishability of exchanged source preparations."""

import itertools
import math

import numpy as np

from ..particle_hole.__main__ import SOURCE, branches, references


def visibility_bound(wrong_on_even, wrong_on_odd):
    """Order-distance factor for uniform wrong-sign bounds on the two parity spaces."""
    for error in (wrong_on_even, wrong_on_odd):
        if not math.isfinite(error) or not 0 <= error <= 1:
            raise ValueError("a parity calibration error must be a probability")
    if wrong_on_even + wrong_on_odd >= 1:
        return 1.0
    return (math.sqrt((1 - wrong_on_even) * wrong_on_odd)
            + math.sqrt(wrong_on_even * (1 - wrong_on_odd)))


def compare_orders(wrong_on_even, wrong_on_odd):
    """All sign × ordered level outcomes, for a coherent and a classical sign meter."""
    limit = visibility_bound(wrong_on_even, wrong_on_odd)
    modes, _, _ = references()
    basis = np.column_stack(modes)
    pair = np.kron(basis, basis)
    # One clear and one marked stock at fixed hosts, in both physical orders.
    inputs = pair[:, [3, 18]]
    identity = np.eye(36)
    swap = identity.reshape(6, 6, 36).swapaxes(0, 1).reshape(36, 36)
    parity = np.stack(((identity + swap) / 2, (identity - swap) / 2))
    # Calibrations are P(report | true parity), with both columns normalized.
    report = np.array([[1 - wrong_on_even, wrong_on_odd],
                       [wrong_on_even, 1 - wrong_on_odd]])
    weak = []
    noisy = []
    for weights in report:
        coherent = sum(math.sqrt(w) * p for w, p in zip(weights, parity, strict=True))
        weak.append(abs(pair.conj().T @ coherent @ inputs)**2)
        noisy.append(sum(w * abs(pair.conj().T @ p @ inputs)**2
                         for w, p in zip(weights, parity, strict=True)))
    output = {}
    for name, banks in (("weak", weak), ("noisy_sharp", noisy)):
        bank = np.stack(banks).reshape(2, 6, 6, 2)
        np.testing.assert_allclose(bank.sum(axis=(0, 1, 2)), 1, atol=1e-12, rtol=0)
        np.testing.assert_allclose(bank.sum(axis=(1, 2)), np.repeat(
            report.mean(axis=1)[:, None], 2, axis=1), atol=1e-12, rtol=0)
        distance = float(abs(bank[..., 0] - bank[..., 1]).sum() / 2)
        affinity = sum(math.sqrt(x * y) for x, y in report)
        expected = affinity if name == "weak" else 0
        if abs(distance - expected) > 2e-12 or distance > limit + 2e-12:
            raise ArithmeticError("ordered sector readings violate the sign calibration")
        output[name] = {"distance": distance, "sign_left_right_source": bank.tolist()}
    return output


def verify_native_instrument():
    """Check K S = ± K in the entire source space, before choosing a terminal meter."""
    swap = np.eye(36).reshape(6, 6, 36).swapaxes(0, 1).reshape(36, 36)
    native = branches(SOURCE)
    completeness = sum(k.conj().T @ k for k in itertools.chain.from_iterable(native))
    np.testing.assert_allclose(completeness, np.eye(36), atol=2e-12, rtol=0)
    residuals = []
    for sign, operators in zip((1, -1), native, strict=True):
        errors = [float(np.linalg.norm(k @ swap - sign * k, ord=2)) for k in operators]
        if max(errors) > 2e-12:
            raise ArithmeticError("a native comparison branch preserves source-order information")
        residuals.extend(errors)
    return max(residuals)
