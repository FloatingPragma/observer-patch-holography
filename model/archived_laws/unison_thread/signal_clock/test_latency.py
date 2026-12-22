"""Independent grid envelopes, offsets and reciprocal error arithmetic."""

import json

import numpy as np

from . import latency as m


def test_extremes_against_cartesian_product():
    for size in (2, 13, 50, 212):
        rng = np.random.default_rng(size)
        left, right = rng.integers(-40, 40, (2, size))
        for limit in [0, 2, 5, 11, 100]:
            i, j = np.where(left[:, None] + right <= limit)
            if len(i):
                assert m.spans(left, right, limit) == (
                    min(j - i) - 1,
                    max(j - i) + 1,
                    len(i),
                )


def test_independent_enclosures():
    report = m.report()
    assert report == json.loads((m.drift.run.HERE / "latency.json").read_bytes())
    cases = dict(m.drift.trials(m.drift.run.VIEW))
    size = m.GRID
    offsets = (np.arange(2 * size) + 0.5) / size - 1
    groups = []
    for j, (h, send) in enumerate(m.drift.run.SITES):
        values = [r[j] for r in cases.values()]
        # Each sign is checked independently using the clock's native spectrum.
        g = m.drift.station.clock
        init = g.BASIS.conj().T @ m.drift.station.PLUS
        row = (g.BASIS[0] + (-1j if h % 2 else 1) * g.BASIS[3]) / np.sqrt(2)

        def response(t):
            phases = np.exp(-1j * g.THETA * np.asarray(t)[..., None] * g.FREQUENCIES)
            return abs(phases @ (init * row)) ** 2

        for n in (send, send + 1):
            q = response(n + offsets)
            p = response(n)
            radius = 3 * n * 1.001e-7 + 1e-8
            cell = 1.5 / size
            for y in (0, 1):
                den = (q if y else 1 - q) + radius + cell
                num = (p if y else 1 - p) - radius
                difference = np.log(num / den) - m.contribution(h, n)[:, y] / m.UNIT
                assert difference.min() >= -1e-11
                assert difference.max() <= 1.001e-8
        groups.append(m.evidence(values))
    left, right = groups
    # For each difference k, the allowed cells lie on one matrix diagonal.
    lower, upper = report["relative_ticks_over_grid"]
    threshold = report["threshold_ceil"]

    def best(k):
        if k >= 0:
            return min_or_large(left[: len(left) - k] + right[k:])
        return min_or_large(left[-k:] + right[: len(right) + k])

    def min_or_large(values):
        return values.min(initial=2**60)

    for k in (lower + 1, upper - 1):
        assert best(k) <= threshold
    assert all(best(k) > threshold for k in range(upper, len(left)))
    assert all(best(k) > threshold for k in range(-len(left) + 1, lower + 1))
    assert best(size) == report["reciprocal_lower_log_units"]
    assert report["min_directional_error_over_8grid"] == max(size - upper, 0)
