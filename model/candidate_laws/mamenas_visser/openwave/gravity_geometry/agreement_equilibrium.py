"""A saturated, nontrivial finite OPH completion experiment on an observer comparison."""

from math import log, sqrt
import numpy as np
from common import result
from overlap import TURN

N = 2**22
STEPS = 4
EPS = 1 / 12


def initial(t):
    equal = 1 / 3 + t
    return np.full((3, 3), (1 - equal) / 6) + np.eye(3) * (equal / 3 - (1 - equal) / 6)


def terminal(t, word, carried):
    bins = initial(t)
    h = word.bit_count()
    if carried:
        return bins
    a, b = [np.linalg.matrix_power(r, h) ** 2 for r in TURN]
    return a @ bins @ b.T


def draw(t, carried, rng):
    laws = np.stack([terminal(t, h, carried) for h in range(2**STEPS)]) / 2**STEPS
    counts = rng.multinomial(N, laws.ravel() / laws.sum()).reshape(laws.shape)
    assert np.all(counts > 0)
    return counts, laws


def trajectories(t, carried, rng):
    n = 32768
    letters = rng.choice(9, size=n, p=initial(t).ravel())
    a, b = letters // 3, letters % 3
    # Opposite sectors and pure stocks keep AB fair and AA,BB positive.
    bits = rng.integers(0, 2, (n, STEPS))
    active = bits.sum(axis=1)
    if not carried:

        def meter(k, r):
            transition = np.stack(
                [np.linalg.matrix_power(r, j) ** 2 for j in range(STEPS + 1)]
            )
            probs = transition[active, :, k]
            return np.sum(rng.random((n, 1)) > probs.cumsum(axis=1)[:, :2], axis=1)

        a, b = meter(a, TURN[0]), meter(b, TURN[1])
    return dict(screens=n, agreements=int(np.count_nonzero(a == b)))


def run():
    rng = np.random.default_rng(190021)
    rows = []
    for carried in (True, False):
        banks, laws = zip(*(draw(t, carried, rng) for t in (0, -EPS, EPS)))
        np.testing.assert_allclose(laws[0], 1 / (9 * 2**STEPS), rtol=0, atol=3e-17)
        for arm in laws:
            np.testing.assert_allclose(
                arm.sum(axis=(0, 1)), np.ones(3) / 3, rtol=0, atol=4e-16
            )
            np.testing.assert_allclose(
                arm.sum(axis=(0, 2)), np.ones(3) / 3, rtol=0, atol=4e-16
            )
        exact = [np.trace(m, axis1=1, axis2=2).sum() for m in laws]
        observed = [int(np.trace(c, axis1=1, axis2=2).sum()) for c in banks]
        derivative = (exact[2] - exact[1]) / (2 * EPS)
        measured = (observed[2] - observed[1]) / (2 * EPS * N)
        width = sqrt(log(2 * 2 / 0.01) / N) / (2 * EPS)
        # Reference P(agree)=1/3 and P(disagree)=2/3. Recover the actual alphabet.
        diagonal = np.eye(3, dtype=bool)
        counts = [
            int(np.count_nonzero(banks[0][:, diagonal])),
            int(np.count_nonzero(banks[0][:, ~diagonal])),
        ]
        assert counts == [48, 96]
        entropy = log(2) * derivative
        exterior = log(counts[0] / counts[1]) * derivative
        assert abs(entropy + exterior) < 1e-14
        assert abs(derivative - measured) < width
        direct = trajectories(EPS, carried, rng)
        assert abs(direct["agreements"] / direct["screens"] - exact[2]) < 0.015
        rows.append(
            dict(
                carried_analyzers=carried,
                enrolled_counts_W_and_two_lines=[c.tolist() for c in banks],
                actual_completion_counts=counts,
                agreement_counts=observed,
                expected_agreement=exact,
                analytic_agreement_slope=derivative,
                measured_entropy_slope=measured * log(2),
                simultaneous_99_entropy=[
                    (measured - width) * log(2),
                    (measured + width) * log(2),
                ],
                entropy_slope=entropy,
                expected_log_completion_slope=exterior,
                reference_ceiling_gap_nats=0,
                appointment_control=direct,
            )
        )
    return dict(
        seed=190021,
        bookings=STEPS,
        copies_per_arm=N,
        agreement_perturbation=EPS,
        rows=rows,
    )


if __name__ == "__main__":
    result("agreement-equilibrium", run())
