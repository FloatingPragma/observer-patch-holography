"""Test the finite completion and stationarity premise on the measured region."""

import math
import numpy as np
from mpmath import iv
from common import result
from interval_check import turn, interval
from overlap import TIMES
from regional_readout import words

BANK = 2**26


def matrix_data():
    g = (1 + iv.sqrt(5)) / 2
    golden = turn(g)[0]
    conjugate = turn(1 - g)[0]
    u = iv.matrix([0, 1, g])
    v = iv.matrix([1, g, 0])
    cross = iv.matrix(
        [
            u[1] * v[2] - u[2] * v[1],
            u[2] * v[0] - u[0] * v[2],
            u[0] * v[1] - u[1] * v[0],
        ]
    )
    axis = -(iv.sqrt(2) * (u + v) + cross)
    perp = iv.matrix([0, axis[2], -axis[1]])
    perp = perp / iv.sqrt(sum(z * z for z in perp))
    x = iv.matrix([1, 0, 0])
    return (
        golden,
        conjugate,
        [
            (3 * x * x.T + perp * perp.T + s * (x * perp.T + perp * x.T)) / 4
            for s in (-1, 1)
        ],
    )


def run():
    a, b, stocks = matrix_data()
    rng = np.random.default_rng(1902021)
    rows = []
    for n in TIMES:
        joint = np.zeros((2, n + 1, 2))
        slope = iv.mpf(0)
        r, t = iv.eye(3), iv.eye(3)
        for h in range(n + 1):
            xs = [(r @ stock @ r.T)[0, 0] for stock in stocks]
            assert all(0 < q.a and q.b < 1 for q in xs)
            bx = t[0, 0] ** 2
            assert bx == 1 if h == 0 else 0 < bx.a and bx.b < 1
            wh = iv.mpf(math.comb(n, h)) / 2**n
            slope -= wh * (xs[1] - xs[0]) * iv.ln(xs[0] / (1 - xs[0]))
            for arm, q in enumerate(xs):
                joint[arm, h] = [float((wh * q).mid), float((wh * (1 - q)).mid)]
            r, t = a @ r, b @ t
        score = -np.log(joint[0] / joint[0].sum(axis=1)[:, None])
        banks = [
            rng.multinomial(BANK, v.ravel() / v.sum()).reshape(n + 1, 2) for v in joint
        ]
        actual = float(np.sum((banks[1] - banks[0]) * score) / BANK)
        width = np.ptp(score) * math.sqrt(math.log(2 * len(TIMES) / 0.01) / BANK)
        full = interval(slope)
        assert actual - width <= full[0] <= full[1] <= actual + width
        k = n // 2
        multiplicity = np.array([[2 ** (3 * k), 2 ** (3 * k) - 2**k]] * 2)
        uniform = multiplicity / multiplicity.sum()
        ref, plus = [words(n, arm)[1] for arm in ("minus", "plus")]
        marginal = float(-np.sum((plus - ref) * np.log(ref)))
        deficit = float(np.sum(ref * np.log(ref / uniform)))
        completion_term = float(np.sum((plus - ref) * np.log(multiplicity)))
        assert abs(completion_term) < 2e-13
        rows.append(
            dict(
                bookings=n,
                allowed_words_by_terminal_outcome=multiplicity.tolist(),
                eligible_complete_records=int(multiplicity.sum()),
                reference=ref.tolist(),
                counted_uniform_marginal=uniform.tolist(),
                entropy_ceiling_gap_nats=deficit,
                log_multiplicity_change=0,
                terminal_entropy_direction=marginal,
                joint_entropy_direction_outward=full,
                held_joint_direction=actual,
                simultaneous_99=[actual - width, actual + width],
                conditional_exterior_direction=[v - marginal for v in full],
                counts_H_and_source=[a.tolist() for a in banks],
            )
        )
    return dict(seed=1902021, copies_per_arm=BANK, rows=rows)


if __name__ == "__main__":
    result("regional-completion", run())
