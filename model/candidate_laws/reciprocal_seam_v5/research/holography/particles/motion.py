"""Predict four positions and longer returns from eight ordinary centre frequencies."""

import numpy as np

from . import detectors, exchange as ex, forecast, pulse

SITES = (3, 5, 8, 13)
LATE = (33, 41, 55, 64, 101)
EARLY = ex.STOPS[:5]+ex.TEST
SHOTS = 2**36
# Two contrast tests. Allow all three inversions, 21 rates and a projector each.
QUESTIONS = 62*(2+3*22)


def targets(q):
    spatial = np.stack([ex.reader(q, SITES, j) for j in range(4)], axis=1)
    return np.vstack((ex.reader(q, LATE), spatial.reshape(-1, 6)))


def predict(rates):
    q = pulse.ordinary(rates[:, -3:], SHOTS, QUESTIONS)
    if np.any(q == 0):
        raise ArithmeticError("Unresolved charge difference")
    predicted = np.empty((len(q), 21))
    errors = np.empty_like(predicted)
    mixed = np.zeros(len(q), dtype=bool)
    for k in pulse.CONTRASTS:
        take = q == k
        rows = ex.reader(k, EARLY)
        sizes = np.full(len(EARLY), SHOTS)
        predicted[take], errors[take] = forecast.decode(
            rows, rates[take], sizes, targets(k), fresh=True, comparisons=QUESTIONS,
            terminal=SHOTS)
        weight, error = forecast.decode(rows, rates[take], sizes,
                                        ex.SYMMETRIC[None], comparisons=QUESTIONS)
        mixed[take] = weight[:, 0]+error[0] < 1
    return predicted, errors, mixed


def replay(root):
    _, data = detectors.index(root, "mass-samples")
    records = data["records"]
    if (data["copies"] != SHOTS or tuple(data["unforcedStops"]) != LATE
            or tuple(data["comparisonStops"]) != SITES or len(records) != 62
            or len({r["home"] for r in records}) != 62):
        raise ValueError("Check sample design")
    rates = np.array([[r["counts"][t-1] for t in EARLY] for r in records])/SHOTS
    answer, error, mixed = predict(rates)
    # Reveal other outcomes and the published spectral classification only here.
    high = np.array([r["rank"] > 13 for r in records])
    observed = np.array([r["checks"] for r in records])/SHOTS
    late = np.array([r["later"] for r in records])/SHOTS
    residual = abs(answer-np.column_stack((late, observed.reshape(-1, 16))))
    if np.any(residual > error):
        raise ArithmeticError("Unexplained motion or later return")
    spatial = answer[:, 5:].reshape(-1, 4, 4)
    allowance = error[:, 5:].reshape(-1, 4, 4)
    rotated = np.roll(observed[:, :, 1:], 1, axis=2)
    wrong = abs(rotated-spatial[:, :, 1:]) > allowance[:, :, 1:]
    return dict(words=len(records), high_rank=int(high.sum()),
                wrong_rank=int(sum(high != mixed)), high_rank_tests=int(sum(high)*21),
                late_tests=int(late.size), spatial_tests=int(observed.size),
                max_late=float(residual[:, :5].max()),
                max_spatial=float(residual[:, 5:].max()),
                max_width=float(error.max()), max_ratio=float((residual/error).max()),
                displaced_failures=int(sum(wrong.any(axis=(1, 2)))))
