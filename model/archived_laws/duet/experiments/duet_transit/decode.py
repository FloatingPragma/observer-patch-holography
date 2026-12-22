"""Forecast from unordered visits and subsequent local records, without the simulator map."""

from functools import lru_cache
from itertools import product
from math import asin, cos, exp, log, sin, sqrt

import numpy as np
from scipy.special import rel_entr

P = exp((3 + sqrt(5) - 6) / 32)
Q = P * exp(-1 / 64)


def interval(k, n, comparisons):
    """Two-sided Chernoff inversion for a mean of independent Bernoulli trials."""
    if not 0 <= k <= n or n < 1:
        raise ValueError("Invalid clock total")
    y = k / n
    target = log(2 * comparisons / 0.01) / n

    def outer(limit):
        if y == limit:
            return y
        near, far = y, limit
        for _ in range(60):
            mid = (near + far) / 2
            if rel_entr(y, mid) + rel_entr(1 - y, 1 - mid) > target:
                far = mid
            else:
                near = mid
        return float(far)

    return (outer(0.0), outer(1.0))


def weight(blank, holder, travelling, visits, comparisons=39):
    """Prices from stationary surveys. One travelling amount per twenty-home round."""
    guesses = [blank / (19 * visits), holder / visits, travelling / (20 * visits)]
    bounds = [
        interval(k, n * visits, comparisons)
        for k, n in zip((blank, holder, travelling), (19, 1, 20), strict=True)
    ]
    if bounds[0][0] <= bounds[1][1]:
        raise ValueError("No separation in calibration")

    def amount(p, q, x):
        return 20 * (p - x) / (p - q)

    values = [amount(*row) for row in product(*bounds)]
    return dict(
        marks=visits,
        counts=[blank, holder, travelling],
        calibration=guesses,
        bounds=bounds,
        estimate=amount(*guesses),
        halves=[min(values), max(values)],
    )


def sums(rest, moving, m):
    assert moving.shape == rest.shape and rest.shape[1] == 20
    anchor = int(rest[:, 5].sum())
    return np.array(
        [int(rest.sum()) - anchor, anchor, int(moving.sum()), len(rest) * m]
    )


def coherence(m, p=P, q=Q, phase=True):
    angle = log(p / q) if phase else 0.0
    return (
        p * q + (1 - p) * (1 - q) + 2 * sqrt(p * q * (1 - p) * (1 - q)) * cos(angle)
    ) ** m


def clock_echo(rest, moving, m):
    """Estimate localization twice with disjoint releases. No graph or destinations."""
    z = sums(rest, moving, m)
    p, q = z[0] / (19 * z[3]), z[1] / z[3]
    if q >= p:
        raise ValueError("Clock order unresolved")
    # Centering subtracts the mean across homes without a known blank price.
    a, b = np.split(moving, 2)

    def profile(part):
        rates = part.mean(axis=0) / m
        return (rates.mean() - rates) / (p - q)

    purity = float(0.05 + profile(a) @ profile(b))
    g = coherence(m, p, q)
    return dict(
        concentration=purity,
        forecast=g + (1 - g) * purity,
        calibration=[float(p), float(q)],
    )


@lru_cache(maxsize=32)
def arm(graph, s, t):
    """Recover contact and idle amplitudes from the visit graph and declared settings."""
    adj = np.array(graph)
    idx = np.array(
        [[3 * j + graph[j].index(i) for j in js] for i, js in enumerate(graph)]
    )

    def angle(q):
        return asin(exp((3 + sqrt(5) - q) / 64))

    h = sin(angle(14)) ** 2 / 256
    b = sin((angle(14 - s) - angle(14 + s)) / 2) ** 2 / 256
    v = np.array([sqrt(h / 3)] * 3 + [sqrt(1 - h - b), sqrt(b)])
    d = (1 - h - 2 * b) * np.eye(20)
    d[np.arange(20)[:, None], adj] = h / 3
    # Second-order projected solution for the outbound leg.
    last, now = np.zeros(20), np.eye(20)[5]
    for _ in range(t - 1):
        last, now = now, 2 * (d @ now) - last
    wave = now[:, None] * v
    wave[:, :3] = wave[:, :3].ravel()[idx]
    wave[:, 4] *= -1
    wave -= last[:, None] * v
    q = np.sum(wave * wave, axis=1)
    assert abs(q.sum() - 1) < 2e-10
    q /= q.sum()
    # Independent operator calculation of the following leg and all final slots.
    unit = np.kron(np.eye(20), 2 * np.outer(v, v) - np.eye(5)).reshape(20, 5, 100)
    unit[:, :3] = unit[:, :3].reshape(60, 100)[idx]
    unit[:, 4] *= -1
    path = np.linalg.matrix_power(unit.reshape(100, 100), t)
    launch = np.zeros((20, 5))
    launch[5] = v
    np.testing.assert_allclose(path @ launch.ravel(), wave.ravel(), rtol=0, atol=2e-10)
    columns = (wave[:, :, None] * np.eye(20)[:, None, :]).reshape(100, 20)
    return q, path @ columns, path.T @ columns, v


def factors(counts, m):
    return counts * log(Q / P) + (m - counts) * log((1 - Q) / (1 - P))


def posterior(q, counts, m):
    half = factors(counts, m) / 2
    amp = np.exp(half + 1j * counts / 64)
    norm = abs(amp) ** 2 @ q
    return amp / np.sqrt(norm)[:, None], np.log(norm)


def distribution(columns, amp):
    """Home probability with full conditioning and with location dephased."""
    waves = (amp @ columns.T).reshape(len(amp), 20, 5)
    live = np.sum(abs(waves) ** 2, axis=2)
    separated = (abs(amp) ** 2 @ (columns**2).T).reshape(len(amp), 20, 5).sum(axis=2)
    assert min(live.min(), separated.min()) >= 0
    np.testing.assert_allclose(live.sum(axis=1), 1.0, rtol=0, atol=5e-9)
    np.testing.assert_allclose(separated.sum(axis=1), 1.0, rtol=0, atol=5e-9)
    return live / live.sum(axis=1)[:, None], separated / separated.sum(axis=1)[:, None]


def log_hits(probability, answers):
    chance = probability[np.arange(len(answers)), answers]
    if min(chance) <= 0:
        raise ValueError("Observed an excluded answer")
    return float(np.log(chance).sum())


def likelihood(chances, hits):
    actual = np.where(hits, chances, 1 - np.asarray(chances))
    if min(actual) <= 0:
        raise ValueError("Echo outside support")
    return float(np.log(actual).sum())


def evaluate(graph, s, t, m, rest, moving, detectors):
    q, fwd, rev, v = arm(graph, s, t)
    g = coherence(m)
    base = float(q @ q)
    average = g + (1 - g) * base
    phase_free = coherence(m, phase=False)
    amp, scores = posterior(q, moving, m)
    controls = {
        "empty": np.zeros(len(moving)),
        "stationary": factors(moving[:, 5], m),
        "uniform": np.log(np.exp(factors(moving, m)).mean(axis=1)),
    }
    for split in (0, 4, 8):
        if split != s:
            controls["split_" + str(split)] = posterior(
                arm(graph, split, t)[0], moving, m
            )[1]
    gains = {k: float((scores - other).sum()) for k, other in controls.items()}
    mid = len(detectors) // 2
    clocks = clock_echo(rest[:mid], moving[:mid], m)
    # Reveal the later detectors only after both forecasts are fixed.
    h, sign = np.array(detectors).T
    hits = (h[mid:] == 5) & (sign[mid:] == 0)
    echo = abs(amp[mid:] @ q) ** 2
    np.testing.assert_allclose(
        echo,
        abs((amp[mid:] @ rev.T).reshape(-1, 20, 5)[:, 5] @ v) ** 2,
        rtol=0,
        atol=1e-9,
    )
    assert min(echo) >= 0 and max(echo) < 1 + 1e-10
    conditional = likelihood(np.minimum(echo, 1), hits)
    after = likelihood(average, hits)
    observed = interval(int(hits.sum()), mid, 12)
    forecasts = dict(
        graph=average,
        marks=clocks["forecast"],
        collapse=base,
        real=phase_free + (1 - phase_free) * base,
    )
    echo_result = dict(
        returned=int(hits.sum()),
        trials=mid,
        interval=observed,
        forecasts=forecasts,
        conditional_gain=conditional - after,
        versus_collapse=after - likelihood(base, hits),
        mark_fit=clocks,
        visibility=g,
    )
    # An unobserved sign is summed out for the continuing flights.
    live, separated = distribution(fwd, amp[:mid])
    coherent = np.sum(fwd.sum(axis=1).reshape(20, 5) ** 2, axis=1)
    incoherent = np.sum((fwd**2).reshape(20, 5, 20), axis=(1, 2))

    def marginal(z):
        vec = z * coherent + (1 - z) * incoherent
        return np.tile(vec / vec.sum(), (mid, 1))

    start = log_hits(live, h[:mid])
    alt = {
        "ignore_marks": marginal(g),
        "undisturbed": marginal(1.0),
        "collapse": separated,
    }
    forward = {k: start - log_hits(p, h[:mid]) for k, p in alt.items()}
    return dict(
        split=s,
        steps=t,
        per_home=m,
        marks=gains,
        echo=echo_result,
        forward=forward,
        midpoints=q.tolist(),
        work=weight(*map(int, sums(rest, moving, m))),
    )
