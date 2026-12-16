"""A clock comparison and its short, censored version on the 1235 release."""

import json
from pathlib import Path

import numpy as np

from ..row_26 import path_memory as pm

OUT = Path(__file__).with_suffix(".json")


def clocks(p):
    """Periods to a first hit, using the first strictly later visit on the diagonal."""
    n = len(p)
    mean = np.empty_like(p)
    for j in range(n):
        keep = np.arange(n) != j
        m = np.linalg.solve(np.eye(n - 1) - p[keep][:, keep], np.ones(n - 1))
        mean[keep, j] = m
        mean[j, j] = 1 + p[j, keep] @ m
    distance = (mean + mean.T) / mean.diagonal()[:, None] - 1
    np.fill_diagonal(distance, 0)
    return mean, distance


def cycle(mean, a, b, c):
    return (mean[a, b] + mean[b, c] + mean[c, a]) / mean[a, a]


def finite(p, steps):
    """From 5, stop scoring on first 3 or first subsequent 5. Keep all histories."""
    live = np.eye(7)[4]
    win = 0.0
    for _ in range(steps):
        live = live @ p
        win += live[2]
        live[[2, 4]] = 0
    # Seat 6 can only stay there or report 5 on the next position record.
    assert np.all(p[5, [0, 1, 2, 3, 6]] == 0)
    assert np.all(live[[0, 1, 6]] == 0)
    return float(win), float(win + live[3])


def interval(p45, bounds, error):
    """Allow error on each of three conditional means, including normalization."""
    low, high = bounds
    assert 0 < low - error <= high + error < 1
    assert error < p45 < 1 - error

    def odds(x):
        return (1 - x) / x

    return [
        odds(high + error) / odds(p45 - error),
        odds(low - error) / odds(p45 + error),
    ]


def report():
    data = json.loads(pm.OUT.read_text())
    p = np.array(data["transition"])
    p45 = float(p[3, 4:6].sum())
    p34 = float(p[3, 2] / (1 - p45))
    hold = finite(p, 3)
    mean, d = clocks(p)
    np.testing.assert_allclose(mean.diagonal(), 7, atol=2e-12, rtol=0)
    # One unit from 4 alone. No path counts or contact incidence in the decoder.
    ranges = d * (p45 / (1 - p45))
    depth = np.rint(ranges).astype(int)
    np.testing.assert_allclose(ranges, depth, rtol=0, atol=1e-11)
    return dict(
        depth=depth.tolist(),
        manifest=data["manifest"],
        names=data["position_names"],
        start=data["start"],
        origin_rates_4_5=data["skip_plus"]["first"][3:5],
        from_4=dict(p45=p45, p34=p34, predicted_53=1 / (1 / p45 + 1 / p34 - 1)),
        from_5=dict(
            three_periods=hold,
            four_periods=finite(p, 4),
            ratio_at_error_005=interval(p45, hold, 0.005),
        ),
        mean_periods=mean.tolist(),
        normalized_35_45_14_25=[d[2, 4], d[3, 4], d[0, 3], d[1, 4]],
        tours_over_recurrence=[cycle(mean, 6, 1, 3), cycle(mean, 6, 3, 1)],
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
