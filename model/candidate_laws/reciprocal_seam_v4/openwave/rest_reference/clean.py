"""Transmission across a live electric step with an exactly empty guard at both stops."""

from fractions import Fraction as F
from functools import cache
from hashlib import sha256
from math import factorial, pi

import numpy as np

from ...research.free_records.box import cli
from ..threshold_readout.induced import calibration
from . import step

N = step.N
SIDE = 88
GUARD = N - 2 * SIDE
COLS = GUARD + 1
SWEEPS = 80
FIELD = F(68, 27)
RATE = F(7853981633974483, 10**16)
AMPLITUDE = 2**26
GATE = 2**28
BOUND = F(721, 1000)


def angle_certificate():
    # Machin's identity for pi/4 with rational alternating series bounds.
    def atan(q):
        lo = sum(F((-1) ** j, (2 * j + 1) * q ** (2 * j + 1)) for j in range(16))
        return lo, lo + F(1, 33 * q**33)

    a, b = atan(5)
    c, d = atan(239)
    tol = F(1, 10**15)
    assert RATE - tol < 4 * a - d < 4 * b - c < RATE + tol
    assert FIELD + 2 * RATE < 5
    tail = F(5**41, factorial(41))
    # Dimension <= 2, two scalar parts of each entry, sqrt(2) < 3/2.
    assert 2 * tol + tail + F(3, 2 * GATE) < F(1, 2**27)


@cache
def block(fields):
    """Round real and imaginary parts after degree 40, with exact rationals."""
    h = np.diag([FIELD * k for k in fields]).astype(object)
    if len(fields) == 2:
        h += RATE * np.array([[1, -1], [-1, 1]], dtype=object)
    term = np.eye(len(fields), dtype=object)
    real = term.copy()
    imag = 0 * term
    for j in range(1, 41):
        term = (term @ h) * F(1, j)
        (imag if j % 2 else real)[:] += (-1) ** ((j + 1) // 2) * term
    result = np.array(
        [[[round(GATE * x) for x in row] for row in part] for part in (real, imag)],
        dtype=np.int64,
    )
    assert np.max(np.abs(result)) <= GATE
    return result


def layer_coefficients(layer):
    mates = np.arange(N)
    stay = np.zeros((2, N, 1), dtype=np.int64)
    hop = np.zeros_like(stay)
    for k in layer:
        assert mates[k] == k and mates[k + 1] == k + 1
        mates[k], mates[k + 1] = k + 1, k
    for k, j in enumerate(mates.tolist()):
        fields = (int(k >= step.R),)
        if j != k:
            fields += (int(j >= step.R),)
        m = block(fields)
        stay[:, k, 0] = m[:, 0, 0]
        if j != k:
            hop[:, k, 0] = m[:, 0, 1]
    return mates, *stay, *hop


def propagate(columns, layers):
    """Integer components in, integer components out. All products fit int64."""
    x, y = columns
    assert x.dtype == y.dtype == np.int64
    assert 4 * GATE * (2 * AMPLITUDE) + GATE // 2 < 2**63
    matrices = [layer_coefficients(layer) for layer in layers]
    for _ in range(SWEEPS):
        for mate, a, b, c, d in matrices:
            assert np.max(np.abs(x)) <= 2 * AMPLITUDE
            assert np.max(np.abs(y)) <= 2 * AMPLITUDE
            u = a * x - b * y + c * x[mate] - d * y[mate]
            v = b * x + a * y + d * x[mate] + c * y[mate]
            x, y = (u + GATE // 2) // GATE, (v + GATE // 2) // GATE
    return np.stack([x, y])


def gram_bounds(columns):
    x, y = columns
    assert x.shape == y.shape == (SIDE, COLS)
    assert np.max(np.abs(columns)) <= AMPLITUDE
    assert 2 * SIDE * AMPLITUDE**2 < 2**63
    real = x.T @ x + y.T @ y
    imag = x.T @ y - y.T @ x
    lo, hi = [], []
    for i in range(COLS):
        r = sum(
            abs(int(real[i, j])) + abs(int(imag[i, j])) for j in range(COLS) if i != j
        )
        lo.append(int(real[i, i]) - r)
        hi.append(int(real[i, i]) + r)
    return F(min(lo), AMPLITUDE**2), F(max(hi), AMPLITUDE**2)


def certify(columns, layers):
    angle_certificate()
    assert (N, SIDE, COLS, len(layers)) == (200, 88, 25, 5)
    assert columns.shape == (2, N, COLS) and not np.any(columns[:, SIDE:])
    low, high = gram_bounds(columns[:, :SIDE])
    assert F(9999, 10000) <= low <= high <= F(10001, 10000)
    out = propagate(columns, layers)
    right, _ = gram_bounds(out[:, -SIDE:])
    assert right >= F(7222, 10000) > F(8498, 10000) ** 2
    # Induct on layers. Input column norm plus the accumulated error stays < 2.
    increments = F(2 + 20, 2**27)
    column_error = SWEEPS * len(layers) * increments
    assert high < F(3, 2) ** 2 and column_error < F(1, 2)
    assert 5 * column_error < F(33, 100000)
    assert (F(8498, 10000) - F(33, 100000)) ** 2 > BOUND * F(10001, 10000)
    assert 5 * FIELD * BOUND - 8 * (RATE + F(1, 10**15)) > F(2796, 1000)
    return column_error


def certify_example(launch, layers, error):
    """Certify the separately published integer preparation as well."""
    x = np.zeros((2, N, 1), dtype=np.int64)
    x[:, :SIDE, 0] = launch.T * (AMPLITUDE // 2**16)
    output = propagate(x, layers)

    def squared(a):
        return F(sum(int(k) ** 2 for k in a.flat), AMPLITUDE**2)

    size = squared(x)
    assert F(9999, 10000) < size < F(10001, 10000)
    guard, right = F(46, 100000), F(90238, 100000)
    assert squared(output[:, SIDE:-SIDE]) < guard**2
    assert squared(output[:, -SIDE:]) > right**2
    assert (right - error) ** 2 > F(814, 1000) * size
    assert (guard + error) ** 2 < F(3, 10**7) * size


def suggest(matrix):
    # Floating point proposes a subspace. No accuracy assumption enters certify.
    _, s, vh = np.linalg.svd(matrix[-SIDE:, :SIDE])
    x = np.zeros((N, COLS), dtype=complex)
    x[:SIDE] = vh[:COLS].conj().T
    peak = x[np.argmax(abs(x), axis=0), np.arange(COLS)]
    x *= np.exp(-1j * np.angle(peak))
    rounded = np.rint(2**20 * np.stack([x.real, x.imag])).astype(np.int64)
    bank = rounded * (AMPLITUDE // 2**20)
    # A separate rounded and phased launch, requiring no null-space solver.
    first = x[:SIDE, 0].copy()
    launch = np.rint(2**16 * np.stack([first.real, first.imag], axis=1))
    return bank, float(s[COLS - 1] ** 2), launch.astype(np.int64)


def terminal_bank(matrix, bank):
    # Diagonal single launches, above it sums, below it quarter-turn sums.
    x = (bank[0] + 1j * bank[1]) / AMPLITUDE
    out = matrix[-SIDE:] @ x
    rates = np.empty((COLS, COLS))
    for i in range(COLS):
        for j in range(i, COLS):
            for z in (0,) if i == j else (1, 1j):
                scale = np.linalg.norm(x[:, i] + z * x[:, j]) ** 2
                pair = (j, i) if z == 1j else (i, j)
                rates[pair] = np.linalg.norm(out[:, i] + z * out[:, j]) ** 2 / scale
    reconstructed = recover(rates, x.conj().T @ x)
    np.testing.assert_allclose(reconstructed, out.conj().T @ out, rtol=0, atol=2e-14)
    # Twice the reconstruction error covers every record in the error band.
    assert (F(8498, 10000) - F(33, 100000)) ** 2 - F(196, 1000) > F(525, 1000) * F(
        10001, 10000
    )
    assert 5 * FIELD * F(525, 1000) > F(44, 7)
    return dict(
        input_sha256=sha256(bank.astype("<i8").tobytes()).hexdigest(),
        probability_error=0.001,
        gram_error=0.098,
        worst_certified_probability=0.525,
        rates=rates.tolist(),
    )


def recover(rates, gram):
    diag = rates.diagonal() * gram.diagonal().real
    h = np.diag(diag.astype(complex))
    for i in range(COLS):
        for j in range(i + 1, COLS):
            norm = (gram[i, i] + gram[j, j]).real
            base = diag[i] + diag[j]
            a = rates[i, j] * (norm + 2 * gram[i, j].real) - base
            b = rates[j, i] * (norm - 2 * gram[i, j].imag) - base
            h[i, j] = (a - 1j * b) / 2
            h[j, i] = h[i, j].conjugate()
    return h


def trial(matrix, launch):
    x = launch[:, 0] + 1j * launch[:, 1]
    vector = x / np.linalg.norm(x)
    flight = matrix[:, :SIDE]
    coherent = abs(flight @ vector) ** 2
    marked = abs(flight) ** 2 @ abs(vector) ** 2

    def counts(a):
        return [float(s.sum()) for s in (a[:SIDE], a[SIDE:-SIDE], a[-SIDE:])]

    return counts(coherent), counts(marked)


def read(mounted=False):
    data = step.wire(mounted)
    layers = data["layers"]
    assert (step.R, step.CUT) == (100, 99)
    assert sorted(sum(layers, [])) == list(range(N - 1))
    g, chi, sha = calibration()
    assert abs(g - pi / 4) < 1e-12 and abs(chi - 1 / 108) < 1e-12
    flight = np.linalg.matrix_power(step.sweep(layers, float(FIELD), pi / 4), SWEEPS)
    bank, estimate, launch = suggest(flight)
    error = certify(bank, layers)
    certify_example(launch, layers, error)
    passed, marked = trial(flight, launch)
    assert passed[1] < 3e-7 and passed[2] > 0.814
    assert marked[2] < 0.38
    blocked = step.sweep(layers, float(FIELD), pi / 4, cut=True)
    disabled, _ = trial(np.linalg.matrix_power(blocked, SWEEPS), launch)
    assert disabled[2] == 0
    return dict(
        **{
            k: data[k]
            for k in ("release", "level", "seed", "manifest_sha256", "archive_sha256")
        },
        calibration_sha256=sha,
        cut_holders=data["holders"][step.CUT : step.R + 1],
        offset=34,
        guard_holders=data["holders"][SIDE:-SIDE],
        sweeps=SWEEPS,
        counts=SWEEPS * len(layers),
        proof=dict(
            columns=COLS,
            suggested_last_squared=estimate,
            input_gram_upper=1.0001,
            rounded_output_gram_lower=0.7222,
            operator_error_upper=0.00033,
            certified_probability_lower=float(BOUND),
            work_per_sweep_lower=float(5 * FIELD * BOUND),
            work_per_count_lower=float(FIELD * BOUND),
        ),
        receiver=terminal_bank(flight, bank),
        example=dict(
            launch_integer_real_imag=launch.tolist(),
            regions=["left_88", "guard_24", "right_88"],
            released=passed,
            launch_marked=marked,
            contact_disabled=disabled,
        ),
    )


if __name__ == "__main__":
    cli(read, __file__)
