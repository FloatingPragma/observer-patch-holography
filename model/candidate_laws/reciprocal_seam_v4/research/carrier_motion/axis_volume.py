"""A direct signed score of one home word for each of four volume readings.

Only the registered instrument and angular comparisons fix the score.
No sample of the target measurement enters calibration. All arithmetic
checking rank and residuals after amplitude enclosure is integral.
"""

import json
from fractions import Fraction
from itertools import permutations
from math import isqrt, log, sqrt

import numpy as np
from flint import fmpz_mat

from . import axis_bulk as b
from . import axis_future as f
from . import axis_words as w

QUESTIONS = ("noncoplanar", "mean_tetrahedra", "nonzero_simplex", "mean_four_simplices")
MAXIMA = (1, 4, 1, 12)
TARGET_ERROR = 28_000_000


def last_effects(nine, three):
    """Rounded effects for the five positions, in chronological order."""
    _, _, start, seat = w.apparatus()
    loc = np.stack([np.flatnonzero(mask) for mask in (seat == 1).T])
    loc = np.concatenate([loc, loc + 140], axis=1)
    a = np.concatenate((start.real, start.imag)).astype(np.int64) * w.SCALE
    for _ in range(6):
        a = w.fixed_product(nine, a)
    a = w.fixed_product(three, a)
    blocks = three[loc[None, :, :, None], loc[:, None, None, :]]
    # Split on the first outcome to keep working memory bounded.
    for site in loc:
        x = w.fixed_product(three[loc[:, :, None], site], a[site])
        for _ in range(3):
            x = w.fixed_product(blocks[None], x.reshape(-1, 7, 1, 40, 20))
            x = x.reshape(-1, 40, 20)
        left = np.concatenate([x, np.concatenate([-x[:, 20:], x[:, :20]], 1)], 2)
        z = w.fixed_product(left.transpose(0, 2, 1), x)
        r, i = z[:, :20], z[:, 20:]
        yield np.column_stack(
            [r.diagonal(axis1=1, axis2=2), 2 * r[:, w.I, w.J], 2 * i[:, w.I, w.J]]
        )


def abs_det(x):
    """Small integer determinants by permutations, each entry at most four."""
    n = x.shape[-1]
    assert x.shape[-2] == n and n <= 4 and np.max(abs(x)) <= 4
    y = np.zeros(x.shape[0], dtype=np.int64)
    for p in permutations(range(n)):
        sign = (-1) ** sum(i > j for k, i in enumerate(p) for j in p[k + 1 :])
        y += sign * np.prod(x[:, np.arange(n), p], axis=1)
    return abs(y)


def integers(frame):
    # Read a,b,a,c,a,-c using equality of whole Gram columns.
    g = np.array(frame["gram"])
    basis = g[:, [0, 1, 3]]
    arcs = np.array([[1, 0, 0], [0, 1, 0], [1, 0, 0], [0, 0, 1], [1, 0, 0], [0, 0, -1]])
    assert np.array_equal(g, basis @ arcs.T)
    sites = np.vstack(
        [np.zeros(3, dtype=int), np.cumsum(arcs[:5], 0), arcs[:2].sum(0) + arcs[5]]
    )
    x = sites[f.paths()]
    # For five points the two signs of the affine dependence give
    # two triangulations. Zeros and repeated vertices are harmless.
    twice = np.zeros(len(x), dtype=np.int64)
    for skip in range(5):
        q = np.delete(x, skip, axis=1)
        twice += abs_det(q[:, 1:] - q[:, :1])
    assert not (twice % 2).any()
    clock = np.broadcast_to(np.arange(1, 5)[None, :, None], (len(x), 4, 1))
    return twice // 2, abs_det(np.concatenate((x[:, 1:] - x[:, :1], clock), axis=2))


def masks(frame):
    hull, _ = f.spatial_bins(frame["points"])
    simplex, _ = f.bins(frame["points"])
    assert np.array_equal(integers(frame), (hull, simplex))
    a = np.stack((hull > 0, hull, simplex > 0, simplex))
    assert tuple(a.max(1)) == MAXIMA
    return a


def score(
    rows, back, targets, maxima=MAXIMA, word_error=54 * 18100, target_error=TARGET_ERROR
):
    # Remove the constant part by projecting the input to trace one.
    # In the dual map this subtracts a trace, then adds one fixed
    # number to the score of every word.
    trace = targets[:, :20].sum(1) / (20 * w.SCALE)
    centred = targets / w.SCALE - trace[:, None] * w.dual(np.eye(20))
    proposal = centred @ (back / w.DEN) + trace[:, None]
    weights = np.rint(proposal * w.DEN).astype(np.int64)
    # The candidate may use floating point. Its check may not.
    product = fmpz_mat(weights.tolist()) * fmpz_mat(rows.tolist())
    errors = []
    for i, c in enumerate(maxima):
        norm = 1 + isqrt(sum(int(v) ** 2 for v in weights[i])) // w.DEN
        r2 = sum(
            (int(product[i, j]) - int(t) * w.DEN) ** 2 for j, t in enumerate(targets[i])
        )
        allowance = Fraction(1 + isqrt(r2), w.DEN * w.SCALE) + Fraction(
            word_error * norm + target_error * c, w.SCALE
        )
        errors.append(1 + int(allowance * 10**12))
    return weights, errors


def certify(nine, targets, home):
    rows = w.effects(nine, home)
    # Prefix probabilities are marginals including the measurement
    # at 45. The 54 measurement is ignored with all its outcomes.
    prefix = rows.reshape(243, 3, 400).sum(1)
    tests = np.vstack([prefix, targets]).T.copy()
    extra_error = 16 * 3 * 2 * 18100 + sum(MAXIMA) * TARGET_ERROR
    independent = w.enclose_inverse(tests, w.inverse_estimate(tests), extra_error)
    weights, errors = score(rows, w.inverse_estimate(rows), targets)
    return independent, weights, errors


def direct(weights, errors, panel, n, rate_scale):
    # Simultaneous two-sided Hoeffding bound over 2*8*4 scores.
    ranges = np.ptp(weights, axis=1) / w.DEN
    allowances = np.array(errors) / 1e12 + ranges * sqrt(log(2 * 64 / 0.001) / (2 * n))
    results = {}
    for key, row in panel["local_words"].items():

        def average(counts, unit):
            assert len(counts) == 729 and min(counts) >= 0
            return [
                sum(int(a) * int(c) for a, c in zip(v, counts, strict=True))
                / (unit * w.DEN)
                for v in weights
            ]

        assert sum(row["counts"]) == n
        results[key] = {
            "rates": average(row["rate_units"], rate_scale),
            "sample": average(row["counts"], n),
        }
    return allowances.tolist(), results


def generate(data):
    assert data["source"] == json.loads(b.CERT.read_bytes())["source"]
    assert data["alphabet"] == list(w.LETTERS) and data["writes"] == [
        9,
        18,
        27,
        36,
        45,
        54,
    ]
    nine = w.constrained_step()
    three = w.constrained_step(1)
    path = np.vstack(list(last_effects(nine, three)))
    # By positivity, normalization and Cauchy-Schwarz each column's
    # absolute sum is at most two plus the rounding error. Sum the
    # chunks first with Python integers to check the int64 bound.
    assert path.shape == (7**5, 400)
    absolute = np.array([sum(map(int, abs(col))) for col in path.T])
    assert max(absolute) < 3 * w.SCALE
    table = masks(b.ruler(data, 0))
    assert np.array_equal(table, masks(b.ruler(data, 1)))
    targets = table @ path
    panels = []
    for i, home in enumerate(w.HOMES):
        panel = data["panels"][i]
        assert panel["observer"] == data["source"]["holders"][home]
        independent, weights, errors = certify(nine, targets, home)
        bound, results = direct(
            weights, errors, panel, data["word_trials"], data["rate_scale"]
        )
        panels.append(
            {
                "observer": panel["observer"],
                "prefix_and_four_readings_rank_247": independent,
                "absolute_bias_upper_trillionths": errors,
                "simultaneous_error_at_999_per_1000": bound,
                "scores_numerator": weights.tolist(),
                "predictions": results,
            }
        )
    return {
        "source": data["source"],
        "scope": "2a and 2b. Direct volume predictions for a released visitor on fresh matched copies, in tetrahedral and four-simplex units. Conditional on angular calibration and the registered detectors. Signed scores in lexicographic word order on the alphabet 0,1,4.",
        "alphabet": data["alphabet"],
        "writes": data["writes"],
        "positions": b.MARKS,
        "questions": QUESTIONS,
        "denominator": w.DEN,
        "panels": panels,
    }


if __name__ == "__main__":
    print(
        json.dumps(
            generate(json.loads(b.INPUT.read_bytes())), indent=1, allow_nan=False
        )
    )
