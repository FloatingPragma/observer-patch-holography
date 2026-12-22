"""Directed rational bound on the existing eight-word native parent meter."""

from fractions import Fraction as F
from dataclasses import dataclass
from math import factorial, inf, isqrt, nextafter, pi

import numpy as np


BITS = 128
SCALE = 1 << BITS
ORDER = 26


def up(x):
    """Round a nonnegative Fraction outward to the arithmetic grid."""
    return F(-(-x.numerator * SCALE // x.denominator), SCALE)


def root_up(x):
    return F(1 + isqrt(-(-x.numerator * SCALE**2 // x.denominator)), SCALE)


def root_down(x):
    return F(isqrt(x.numerator * SCALE**2 // x.denominator), SCALE)


def float_upper(x):
    return nextafter(float(x), inf)


@dataclass(frozen=True)
class Operator:
    real: np.ndarray
    imag: np.ndarray
    radius: F

    def rounded_product(self, re, im, other):
        # The ideal operators are contractions. Frobenius error from
        # rounding both components of each entry is at most d/SCALE.
        roundoff = F(len(re), SCALE)
        radius = up(self.radius + other.radius + self.radius * other.radius + roundoff)
        return Operator((re + SCALE // 2) // SCALE, (im + SCALE // 2) // SCALE, radius)

    def __matmul__(self, other):
        return self.rounded_product(
            self.real @ other.real - self.imag @ other.imag,
            self.real @ other.imag + self.imag @ other.real,
            other,
        )

    def tensor(self, other):
        return self.rounded_product(
            np.kron(self.real, other.real) - np.kron(self.imag, other.imag),
            np.kron(self.real, other.imag) + np.kron(self.imag, other.real),
            other,
        )


def diagonal(bits):
    box = np.diag([int(v) * SCALE for v in bits]).astype(object)
    return Operator(box, np.zeros_like(box), F(0))


def exponential(h, delay):
    """Round the Taylor polynomial, then square with exact outward bounds."""
    h = np.asarray(h)
    assert np.array_equal(h, h.T) and np.max(abs(h.imag)) == 0.0
    exact = np.array([[F(float(v.real)) for v in row] for row in h], dtype=object)
    assert all(val.denominator <= 16 for val in exact.ravel())
    time = F(float(delay))
    x = exact * time
    eta = max(sum(abs(z) for z in row) for row in x)
    steps = 0
    while eta > F(1, 8):
        eta /= 2
        steps += 1
    x /= 2**steps
    term = np.eye(len(x), dtype=int).astype(object)
    re, im = term.copy(), np.zeros_like(term)
    for k in range(1, ORDER + 1):
        term = term @ x / k
        signed = 1 if k % 4 in (0, 3) else -1
        if k % 2:
            im += signed * term
        else:
            re += signed * term
    # The row sum bounds the Hermitian operator norm. The omitted terms are
    # at most the first omitted term times the infinite geometric tail.
    tail = eta ** (ORDER + 1) / factorial(ORDER + 1) / (1 - eta / (ORDER + 2))
    grid_error = F(len(re), SCALE)
    to_grid = np.vectorize(lambda value: round(value * SCALE), otypes=[object])
    op = Operator(to_grid(re), to_grid(im), up(tail + grid_error))
    for _ in range(steps):
        op = op @ op
    return op


def phase_bound(operation, rail, exchange):
    """Enclose the best unit common phase comparison on the recorded branch."""
    keep = (6, 5)
    real, imag = operation.real[:, keep], operation.imag[:, keep]
    col = 0 if rail == 1 else 1
    a, b = keep[col], keep[1 - col]
    # J has two nonzero entries (1/2, exchange/2) in this column.
    # ||J||_F^2=1/2 gives the exact Hilbert projection coefficient.
    lr = F(real[a, col] + exchange * real[b, col], SCALE)
    li = F(imag[a, col] + exchange * imag[b, col], SCALE)
    errors = []
    signs = {a: F(1, 2), b: F(exchange, 2)}
    for i in range(8):
        for j in range(2):
            target = signs.get(i, F(0)) if j == col else F(0)
            errors.extend((F(real[i, j], SCALE) - target * lr,
                           F(imag[i, j], SCALE) - target * li))
    squared = sum(e * e for e in errors)
    residual = root_up(squared)
    modulus_error = abs(1 - lr * lr - li * li)
    # With `p=λ/|λ|`, |λ-p| <= |1-|λ|²| and ||J||_F <= 1.
    assert lr or li
    # Any scalar multiple of J leaves the orthogonal residual unchanged.
    # The restricted matrix has two columns, so ||E||_F <= sqrt(2)||E||_2.
    lower = max(F(0), (root_down(squared) - 2 * operation.radius) / 2)
    return lower, up(operation.radius + residual + modulus_error)


def certificate(native, timing, detune=0.0):
    verify = native.verify
    wait, dwell = timing["pin_private_wait"], timing["pin_dwell"]
    e5 = verify.private(5, 2)
    delay = exponential(np.diag((0, 0, e5, e5)), wait + detune)
    half = exponential(verify.blank((5, 6)), dwell / 2)
    phase = (delay @ half @ delay @ half).tensor(diagonal((1, 1)))
    inv_phase = phase @ phase @ phase

    def turn(dt):
        spectator = exponential(np.diag((0, e5)), dt)
        return spectator.tensor(exponential(verify.blank((6, 6)), dt))

    forward = inv_phase @ turn(pi / 2) @ phase
    reverse = inv_phase @ turn(3 * pi / 2) @ phase
    project = {sign: diagonal(bool(i & 2) == (sign == 1) for i in range(8))
               for sign in (1, -1)}
    branches = {}
    for rail, first in project.items():
        for exchange, second in project.items():
            native_branch = reverse @ second @ forward @ first
            branches[f"{rail}:{exchange}"] = phase_bound(native_branch, rail, exchange)
    largest = max(hi for _, hi in branches.values())
    return {
        "exact_binary64_dwell_wait_and_turns": [float(t).hex()
                                                for t in (dwell, wait + detune, pi / 2, 3 * pi / 2)],
        "basis_word_count_with_guard_pin": 8,
        "dyadic_arithmetic_grid_bits": BITS,
        "taylor_order_before_squaring": ORDER,
        "operator_error_interval_after_best_common_phase_by_branch": {
            k: [max(0.0, nextafter(float(lo), -inf)), float_upper(hi)]
            for k, (lo, hi) in branches.items()
        },
        "operator_error_upper": float_upper(largest),
        "subnormalized_later_event_allowance_for_each_exchange_sign": float_upper(4 * largest),
    }
