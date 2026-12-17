"""A single binary visitor detector suffices for all charge histories.

At the particular three-write cadence after 57, even the distribution
of the first position alone suffices. Verify the reduction independently
using the full generators and the four signed word scores.
"""

import json
from itertools import combinations
from math import log, pi, sin, sqrt

import numpy as np
from flint import fmpz_mat
from scipy.linalg import qr

from . import axis_bulk as b
from . import axis_future as f
from . import axis_tapes as t
from . import axis_volume as v
from . import axis_words as w

ERROR = 32 * 24100


def dimensions():
    words = t.rim_budget.n.WORDS
    z = np.zeros((20, 20), dtype=np.int64)
    for i, j in combinations(range(6), 2):
        for row, word in enumerate(words):
            out = list(word)
            out[i], out[j] = out[j], out[i]
            z[row, words.index(tuple(out))] += 1
    multis = [
        20 - fmpz_mat((z - x * np.eye(20, dtype=int)).tolist()).rank()
        for x in [15, 9, 5, 3]
    ]
    assert sum(multis) == 20 and sum(n**2 for n in multis) == 132
    return multis


def transition():
    # Stochastic effects for one monitored period only. The order is
    # important. Each edge of the tree occurs exactly once.
    src, s, _, _labels = w.apparatus()
    price = np.asarray(s.fluxes, dtype=int) ** 2
    for k, (i, j) in enumerate(s.edges):
        active = np.isin(
            np.asarray(s.words)[:, [s.owners.index(i), s.owners.index(j)]], 1
        ).any(1)
        assert np.array_equal(
            abs(price[:, k] - price[s.swaps[k], k]), active.astype(int)
        )
    g = pi / 4
    a = sqrt(g * g + 1 / 216**2)
    q = (g * sin(a) / a) ** 2
    P = np.eye(7)
    for layer in src["layers"]:
        for i, j in layer:
            ends = [i - 1, (j or 7) - 1]
            P[:, ends] = P[:, ends] @ np.array([[1 - q, q], [q, 1 - q]])
    return P


def block_test(P):
    loc = np.stack([np.flatnonzero(row) for row in (w.apparatus()[3] == 1).T])

    def blocks(u):
        a = u[loc[None, :, :, None], loc[:, None, None, :]]
        return a.conj().swapaxes(-1, -2) @ a

    u = t.native_period()
    err = np.max(abs(blocks(u) - P[:, :, None, None] * np.eye(20)))
    blank = blocks(u @ u)
    spread = np.ptp(np.linalg.eigvalsh(blank), axis=-1)
    i, j = np.unravel_index(np.argmax(spread), spread.shape)
    return {
        "max_block_error": float(err),
        "skipped_stop_pair": [int(i + 1), int(j + 1)],
        "skipped_stop_probability_spread": float(spread[i, j]),
    }


def initial_effects(six):
    _, _, start, seats = w.apparatus()
    a = np.vstack((start.real, start.imag)).astype(np.int64) * w.SCALE
    nine = w.constrained_step()
    for _ in range(6):
        a = w.fixed_product(nine, a)
    a = w.fixed_product(w.constrained_step(1), a)
    loc = np.stack([np.flatnonzero(row) for row in (seats == 1).T])
    ix = np.concatenate([loc, loc + 140], 1)
    x = a[ix]
    y = w.fixed_product(six[np.ix_(ix[-1], ix[-1])], x[-1])
    x = np.concatenate([x, y[None]])
    left = np.concatenate([x, np.concatenate([-x[:, 20:], x[:, :20]], 1)], 2)
    z = w.fixed_product(left.transpose(0, 2, 1), x)
    r, i = z[:, :20], z[:, 20:]
    return np.column_stack(
        [r.diagonal(axis1=1, axis2=2), 2 * r[:, w.I, w.J], 2 * i[:, w.I, w.J]]
    )


def calibrate(step, targets, home):
    rows = w.effects(step, home, binary=True)
    _, _, p = qr(rows / w.SCALE, mode="economic", pivoting=True)
    small = rows[:, p[:132]]
    proof = w.enclose_inverse(small, w.inverse_estimate(small), ERROR)
    # The exact charge effects belong to a 132-dimensional subspace.
    # Suppress only the remaining components in the numerical proposal.
    back = np.rint(np.linalg.pinv(rows / w.SCALE, rcond=1e-8) * w.DEN).astype(np.int64)
    scores, errors = v.score(rows, back, targets, (1,) * 8, ERROR, 48200)
    return proof, scores, errors


def binary_records(home, short=False):
    _, _, start, labels = w.apparatus()
    hit = labels[:, home] == 1
    a = start[None]
    u = t.native_period()
    step = u @ u
    for j in range(8):
        z = (u if short and j < 7 else step) @ a
        a = np.stack((z * (~hit[:, None]), z * hit[:, None]), 1).reshape(-1, 140, 20)
    return a.conj().transpose(0, 2, 1) @ a


def skip_check(home, binary, row, targets):
    """Apply both earlier word readers to the path_memory contrast.

    The first position law is matched by construction. No skipped-return
    result is used to choose the coefficients or either home score.
    """
    sites = b.charge_stops()[-5]
    pairs = [(17, 2), (7, 6), (12, 7), (15, 11), (4, 3), (8, 2), (19, 0)]
    cols = np.stack([2 * sites[:, i, j].real for i, j in pairs], 1)
    fix = np.linalg.solve(cols[:-1, :-1], -cols[:-1, -1])
    diff = np.zeros((20, 20))
    for (i, j), a in zip(pairs, [*fix, 1], strict=True):
        diff[i, j] = diff[j, i] = a
    A = w.effects(w.constrained_step(), home)
    trits, errs = v.score(
        A, w.inverse_estimate(A), targets[-2:], (1, 1), 54 * 18100, 48200
    )
    measurements = t.responses(home)
    _, _, start, seat = w.apparatus()
    m = seat[:, 6, None] == 1
    u = t.native_period()
    a = m * (np.linalg.matrix_power(u, 19) @ start)
    k = m * (u @ (u @ a))
    readings = []
    for sign in (1, -1):
        prep = np.eye(20) / 20 + sign * diff / 40
        assert np.linalg.eigvalsh(prep).min() > 0
        d, j = (binary[-2:] / w.DEN) @ b.mean(row, prep)
        c, h = (trits / w.DEN) @ b.mean(measurements, prep)
        exact = float(b.mean(k.conj().T @ k, prep) / b.mean(a.conj().T @ a, prep))
        readings.append(
            {
                "at_seven": float(d),
                "binary": float(j / d),
                "trits": float(h / c),
                "direct": exact,
            }
        )
    return {
        "measure_60_then_forget": float((transition() @ transition())[6, 6]),
        "trit_bias_trillionths": errs,
        "omit_60": readings,
    }


def earliest(three, six, targets, home, reduced):
    # A home on a leaf can read immediately after the edge visit.
    # The projector commutes with the rest of the period.
    certificate, weights, errors = calibrate((three,) * 7 + (six,), targets, home)
    readings = binary_records(home, short=True)
    check = []
    for name, trial in t.launches().items():
        rates = b.mean(readings, trial)
        probabilities = (weights[:7] / w.DEN) @ rates
        check.append((name, (probabilities @ reduced).tolist()))
    visits = [1, 2, 3, 4, 5, 6, 7, 9]
    return {
        "visits": visits,
        "local_writes": [3 * j - (2 if home == 6 else 0) for j in visits],
        "rank_132": certificate,
        "largest_position_bias_trillionths": max(errors[:7]),
        "normalized_volumes": dict(check),
    }


def generate():
    data = json.loads(b.INPUT.read_bytes())
    P = transition()
    paths = f.paths()
    follow = np.prod(P[paths[:, :-1], paths[:, 1:]], axis=1)
    Q = np.zeros((7, len(paths)))
    Q[paths[:, 0], np.arange(len(paths))] = follow
    np.testing.assert_allclose(Q.sum(1), 1, atol=1e-14)
    masks = v.masks(b.ruler(data, 0))
    reduced = Q @ masks.T
    step = w.constrained_step(2)
    targets = initial_effects(step)
    np.testing.assert_allclose(
        targets[:7] / w.SCALE, w.dual(b.charge_stops()[-5]), atol=1e-12
    )
    three = w.constrained_step(1)
    law = f.path_effects()
    panels = []
    for i, home in enumerate(w.HOMES):
        proof, scores, errors = calibrate(step, targets, home)
        row = binary_records(home)
        control = skip_check(home, scores, row, targets)
        extra = errors[7]
        scores = scores[:7]
        errors = errors[:7]
        seq = np.random.default_rng(123548 + i)
        sample_bound = np.array(errors) / 1e12 + np.ptp(scores, 1) / w.DEN * sqrt(
            log(2 * 112 / 0.001) / (2 * t.N)
        )
        forecasts = {}
        for key, prep in t.launches().items():
            x = b.mean(row, prep)
            n = seq.multinomial(t.N, x / x.sum())
            first = (scores / w.DEN) @ x
            measured = (scores / w.DEN) @ (n / t.N)
            observed = b.mean(law, prep)
            forecasts[key] = {
                "position_57": first.tolist(),
                "normalized_volumes": (first @ reduced).tolist(),
                "path_tv": float(abs(first @ Q - observed).sum() / 2),
                "sample_path_tv": float(abs(measured @ Q - observed).sum() / 2),
            }
        panels.append(
            {
                "observer": data["source"]["holders"][home],
                "rank_132": proof,
                "early_survey": earliest(three, step, targets, home, reduced),
                "skipped_return_bias_trillionths": extra,
                "skipped_return_control": control,
                "position_bias_trillionths": errors,
                "max_sample_position_allowance": float(max(sample_bound)),
                "forecasts": forecasts,
            }
        )
    return {
        "source": data["source"],
        "scope": "2a and 2b. Eight yes or no charge measurements on each matched copy. The neutral alternatives of a miss retain coherence. Earlier monitoring is absent on the separate five-position trial.",
        "transposition_multiplicities": dimensions(),
        "local_writes": list(range(6, 49, 6)),
        "transfer": P.tolist(),
        "four_readings_given_position_at_57": reduced.tolist(),
        "cadence_control": block_test(P),
        "panels": panels,
    }


if __name__ == "__main__":
    print(json.dumps(generate(), indent=1, allow_nan=False))
