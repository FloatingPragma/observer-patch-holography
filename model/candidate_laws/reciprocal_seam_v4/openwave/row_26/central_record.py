"""Select a stationary source using repeated undirected central readings.

All decision and mixing bounds below use exact integers. The only inputs
to the controller are times of yes on a two-site occupancy measurement.
"""

from fractions import Fraction as R
import json
from math import comb
from pathlib import Path

import numpy as np

from . import phase_source as modes, six_radii as s

OUT = Path(__file__).with_suffix(".json")
TRIALS = 96
CUT = 34
DEADLINE = 1024
MIX = 256
DEN = 256
ID3 = np.eye(3)

J = np.eye(6)[::-1]
BASES = [(np.eye(6)[:, :3] + sign * J[:, :3]) for sign in (1, -1)]
# One appointment every four free sweeps. On the folded space the
# normalized projections contain no residual square roots.
FOLDS = [w.T @ modes.F @ w / 2 for w in BASES]
YES = np.diag([0, 0, 1])
NO = ID3 - YES


def block(i, j):
    """Matrix of X -> sum_b P_b U_i X U_j* P_b, row-major vectorization."""
    a, b = (np.linalg.matrix_power(FOLDS[k], 4) for k in (i, j))
    return tuple(np.kron(p @ a, (p @ b).conj()) for p in (NO, YES))


def integer_matrix(op, scale):
    """Real form of a dyadic 9 by 9 matrix, with the denominator removed."""
    x = scale * np.block([[op.real, -op.imag], [op.imag, op.real]])
    assert abs(x).max() < 2**40 and (x == np.rint(x)).all()
    return x.astype(np.int64).astype(object)


def tail(i):
    # Measuring fewer than 97 hits includes every timeout. Positive tilt
    # costs no assumption of independence of successive appointment bits.
    no, yes = block(i, i)
    scale = 4 * DEN**2
    g = integer_matrix(no + 0.75 * yes, scale)
    # The two projections leave a block of four entries and one scalar.
    active = [0, 1, 3, 4, 8, 9, 10, 12, 13, 17]
    reduced = g[np.ix_(active, active)]
    assert not g[[k for k in range(18) if k not in active]].any()
    y = np.linalg.matrix_power(reduced, DEADLINE)[:, 4]
    return R(y[0] + y[3] + y[4], scale**DEADLINE) * R(4, 3) ** TRIALS


def mixing(i, j):
    g = integer_matrix(sum(block(i, j)), DEN**2)
    x = np.linalg.matrix_power(g, 64)
    diagonal = ID3.astype(np.int64).ravel()
    target = np.outer(diagonal, diagonal) if i == j else np.zeros((9, 9))
    # Only the first nine columns are needed for the complex Frobenius norm.
    ref = integer_matrix(target, 1)
    den = DEN**128
    diff = (3 * x - den * ref)[:, :9]
    return R((diff * diff).sum(), (3 * den) ** 2)


def classify(i):
    v = np.linalg.matrix_power(FOLDS[i], 4)
    p = R(abs2(v[2, 2]))
    errors = range(CUT, TRIALS + 1) if i == 0 else range(CUT)
    wrong = sum(comb(TRIALS, k) * p**k * (1 - p) ** (TRIALS - k) for k in errors)
    timeout = tail(i)
    return p, wrong, timeout


def abs2(z):
    return R(float(z.real)) ** 2 + R(float(z.imag)) ** 2


def ceil_units(value, units):
    return (value.numerator * units + value.denominator - 1) // value.denominator


def pulse_table(start, side_read=False):
    """Ensemble calculation using unnormalized integer weights on dyadic maps."""
    u = s.T[2] @ s.EYE[start]
    first = np.outer(u, u.conj())
    if side_read:
        first = np.diag(np.diag(first))
    d = np.diag([1, 1, 1j, 1, 1, 1])
    central = d @ first @ d.conj().T
    before = modes.F @ central @ modes.F.conj().T
    signed = np.zeros_like(before)
    by_setting = []
    for z, weight in [(1, 7), (-1, 5)]:
        for a in [1, -1]:
            mask = np.diag([a, 1, z, z, 1, a])
            launch = mask @ before @ mask
            signed += weight * launch
            x = s.A @ launch @ s.A.conj().T
            by_setting.append(str(R(float(np.trace(x[2:4, 2:4]).real))))
    pre = modes.F @ signed @ modes.F.conj().T
    pos = np.array([0, 1, 2, 2, 1, 0])
    out = pre * (pos[:, None] == pos)
    i = start - 2
    assert np.array_equal(out, 4 * (s.EYE + (0 if side_read else (-1) ** i) * J))
    stages = [(first, 1), (central, 1), (before, 1), (signed, 24), (pre, 24), (out, 24)]
    scores = [str(R(float(np.trace(modes.Q @ x).real)) / w) for x, w in stages]
    return out / 24, dict(central_after_A=by_setting, stage_scores=scores)


def no_dark(i):
    # A vector that never returns would be orthogonal to all three rows.
    u = np.linalg.matrix_power(FOLDS[i], 4)
    a, b, c = (np.linalg.matrix_power(u, k)[2] for k in (0, 1, 2))
    # At most 24 binary places, exact in binary64.
    value = abs2(a @ np.cross(b, c))
    assert value > 0
    return str(value)


def read():
    table = {}
    for i, label in enumerate(("even", "odd")):
        p, wrong, late = classify(i)
        assert wrong + late < R(151, 10**12)
        v = BASES[i][:, 2]
        table[label] = dict(
            return_rate=str(p),
            cyclic_determinant_squared=no_dark(i),
            exact_pulses=pulse_table(i + 2)[1],
            wrong_upper_1e18=ceil_units(wrong, 10**18),
            late_upper_1e21=ceil_units(late, 10**21),
            central_score=int((v @ modes.Q @ v).real / 2),
            stationary_score=str(R(7 + 2 * i, 3)),
            stationary_phase_per_pi=str(R(2 + i, 6)),
            central_odd_rate=str(R(i, 3)),
            held_288_signed_five=str(R(2 * i - 1, 48)),
        )
    certificate = []
    for i, j in [(0, 0), (0, 1), (1, 1)]:
        sq = mixing(i, j)
        assert sq < R(1, 1024**2)
        certificate.append(ceil_units(sq, 10**14))
    # Four 64-appointment contractions, Hilbert-Schmidt -> trace distance.
    assert MIX == 4 * 64 and R(151, 10**12) + R(5, 4) * R(1, 1024) ** 4 < R(153, 10**12)
    return dict(
        chart=s.chart(),
        sharp_start=290,
        detector=[290, 481],
        counts_per_read=8,
        first_intervals=TRIALS,
        odd_at_least=CUT,
        decision_deadline=DEADLINE,
        further_reads=MIX,
        total_free_counts=8 * (DEADLINE + MIX),
        sectors=table,
        squared_block_norm_upper_1e14=certificate,
        output_trace_distance_upper_1e12=153,
        one_sweep_return=["1/2", "1/2"],
        which_side_reset_odd_probability="1/2",
        odd_command_for_weak_comparison="499/512",
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2))
