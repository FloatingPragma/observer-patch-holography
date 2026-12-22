"""Post-hoc lower bounds without fitting a particular pair of port generators."""

from math import asin, exp, log, sqrt
import json
import numpy as np

from . import read


def angle(p):
    return asin(sqrt(2 * p))


def gap(x, y, eps):
    lo = max(x[0], y[0]) - eps
    hi = min(x[1], y[1]) + eps
    return max(0.0, angle(lo) - angle(hi))


def bracket_floor(row, eps):
    return (
        9
        / 5
        * sum(
            gap(x, y, eps) ** 2
            for x, y in zip(row["matched"], row["crossed"], strict=True)
        )
    )


def paired_floor(data, alpha=0.05):
    """Bound the mean of the directed contrasts with four Bernoulli tails.

    With no negative counts the upper tail inversion has a closed form.
    For positives invert the Chernoff bound with a bisection. No assumption
    of identical probabilities or independence within a pair.
    """
    changes = []
    for q in (1, 5):
        p = 6 - q
        for j in (-3, 3):
            delta = data[p, q, j][:, :2] - data[q, q, j][:, :2]
            s = (q - p) // 4 * (j // 3)
            changes.extend(delta * np.array([s, -s]))
    x = np.array(changes)
    n = len(x)
    if not np.isin(x, [0, 1]).all():
        raise ValueError("requires zero wrong-direction differences")
    limit = log(4 / alpha) / n
    negative = 1 - exp(-limit)

    def lower(mean):
        if not 0 < mean < 1:
            raise ValueError("interior frequency required")
        low, high = 0.0, mean
        for _ in range(60):
            p = (low + high) / 2
            kl = mean * log(mean / p) + (1 - mean) * log((1 - mean) / (1 - p))
            if kl > limit:
                low = p
            else:
                high = p
        return max(0.0, low - negative)

    delta = [lower(float(y)) for y in x.mean(axis=0)]
    return dict(
        n=n,
        alpha=alpha,
        changes=x.sum(axis=0).astype(int).tolist(),
        upper_negative=negative,
        lower_contrasts=delta,
        mean_K_floor=36 / 5 * sum(z * z for z in delta),
    )


def independent_floor(data, alpha=0.05):
    """Use only home 3 in crossed arms, no shared draws and no matched records."""
    by_sign = {-1: [], 1: []}
    for q in (1, 5):
        p = 6 - q
        for j in (-3, 3):
            by_sign[(q - p) // 4 * (j // 3)].extend(data[p, q, j][:, 0])
    n = len(by_sign[1])
    if len(by_sign[-1]) != n:
        raise ValueError("unbalanced")
    counts = [int(sum(by_sign[s])) for s in (1, -1)]
    observed = (counts[0] - counts[1]) / n
    lower = max(0.0, observed - sqrt(log(1 / alpha) / n))
    return dict(
        per_sign=n,
        alpha=alpha,
        plus_counts=counts,
        observed=observed,
        lower_contrast=lower,
        mean_K_floor=9 / 5 * lower**2,
    )


def report():
    data, brackets, _ = read.collect()
    scans = read.check_scans(brackets, 0.0)
    return dict(
        paired=paired_floor(data),
        independent=independent_floor(data),
        inferred_minima=[
            dict(
                abs_j=j,
                epsilon=eps,
                lower_K=min(bracket_floor(x, eps) for x in scans if abs(x["j"]) == j),
            )
            for j in (1, 3)
            for eps in (0.0, 0.001)
        ],
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=2, allow_nan=False))
