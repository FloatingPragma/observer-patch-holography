"""Distribution at successive shared ready marks, with the detector state summed out."""

import numpy as np


def occupation(spares, steps, p):
    """Mean and variance of the total held at 0 after the next 'steps' services."""
    state = np.arange(spares + 1)
    transition = np.zeros((len(state), len(state)))
    transition[state, np.minimum(state + 1, spares)] += p
    transition[state, np.maximum(state - 1, 0)] += 1 - p
    weights = (p / (1 - p)) ** state
    weights /= weights.sum()
    flow = weights[:, None] * transition
    np.testing.assert_allclose(flow, flow.T, atol=1e-14)
    mean = np.zeros(len(state))
    square = np.zeros(len(state))
    for _ in range(steps):
        square = transition @ (state**2 + 2 * state * mean + square)
        mean = transition @ (state + mean)
    # Start with exactly one spare half at 0. No equilibrium assumption.
    return float(mean[1]), float(square[1] - mean[1] ** 2), float(weights @ state)


def panel(table, steps, p):
    answer = []
    for count, (trials, total) in enumerate(table, 1):
        assert trials > 0
        mean, var, stationary = occupation(count, steps, p)
        answer.append(
            dict(
                starts=int(trials),
                observed=float(total / (trials * steps)),
                predicted=mean / steps,
                standard_error=float(np.sqrt(var / trials) / steps),
                equilibrium=stationary,
                fair=occupation(count, steps, 0.5)[0] / steps,
            )
        )
    return answer
