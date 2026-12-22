"""Private-hand prediction from pooled independent detector counts only."""

from math import log

import numpy as np

MU = 5
BIAS = 4
COPIES = 256
FLOOR = 1e-9


def _phases(counts, du):
    # Columns are separate X, Y (free) and X, Z (biased) preparations.
    x, y, b, z = (2 * counts.mean(axis=1) / COPIES - 1).T
    free = np.arctan2(y, x)
    free[(y < 0) | ((x == 0) & (y == 0))] = np.nan
    biased = np.full_like(x, np.nan)
    np.divide(MU * du * BIAS * b, 1 - z, out=biased, where=z < 1)
    biased[(biased < 0) | (biased > np.pi)] = np.nan
    usable = free[np.isfinite(free)]
    constant = np.full_like(free, usable.mean() if usable.size else np.nan)
    return dict(free=free, biased=biased, constant=constant, reversed=free[::-1])


def _events(hands):
    # Origin 0 is the local release. End is inclusive, start exclusive.
    t, home = np.nonzero(hands)
    end = t + 1
    last = np.zeros(hands.shape[1], dtype=int)
    start = np.empty_like(end)
    for i, h in enumerate(home):
        start[i] = last[h]
        last[h] = end[i]
    return start, end, home % 2, hands[t, home] > 0


def _forecast(phase, start, end, axis):
    bad = ~np.isfinite(phase)
    missing = np.r_[0, np.cumsum(bad)]
    abstain = missing[end] != missing[start]
    phi = np.r_[0.0, np.cumsum(np.where(bad, 0.0, phase))]
    turn = phi[end] - phi[start]
    mean = np.where(axis, -np.sin(turn), np.cos(turn))
    probability = np.clip((1 + mean) / 2, FLOOR, 1 - FLOOR)
    probability[abstain] = 0.5
    return probability, abstain


def _static(gap, axis, yes):
    """Profile an unrestricted probability for each observed (gap, axis)."""
    group = 2 * gap + axis
    n = np.bincount(group)
    k = np.bincount(group[yes], minlength=n.size)
    # Every observed sign has a strictly positive fitted probability.
    observed = np.where(yes, k[group], n[group] - k[group]) / n[group]
    return float(np.log(observed).sum())


def _panel(paths, start, end, axis, yes):
    if not yes.size:
        return dict(reads=0)
    bound = _static(end - start, axis, yes)
    out = dict(
        reads=len(yes), x_reads=int(np.count_nonzero(axis == 0)), static_log_upper=bound
    )
    for name, path in paths.items():
        prob, abstain = _forecast(path, start, end, axis)
        ll = float(np.log(np.where(yes, prob, 1 - prob)).sum())
        out[name] = dict(
            abstained=int(abstain.sum()),
            brier=float(np.mean((prob - yes) ** 2)),
            log_likelihood=ll,
            nats_over_static_bound=ll - bound,
            log10_p_upper=min(0.0, (bound - ll) / log(10)),
        )
    return out


def check(hands, counts, du):
    """Supply only contiguous complete service ages, in original home order."""
    hands, counts = np.asarray(hands), np.asarray(counts)
    if hands.ndim != 2 or not hands.shape[1] or counts.shape != (*hands.shape, 4):
        raise ValueError("expected (ages, homes) signs and four counts per entry")
    if not np.all(np.isin(hands, (-1, 0, 1))):
        raise ValueError("invalid hand sign")
    if counts.dtype.kind not in "iu" or np.any((counts < 0) | (counts > COPIES)):
        raise ValueError("expected integer success counts in 0..256")
    if not np.isfinite(du) or du <= 0:
        raise ValueError("invalid optical step")
    paths = _phases(counts, float(du))
    start, end, axis, yes = _events(hands)
    long = end - start >= 2
    return dict(
        ages=hands.shape[0],
        homes=hands.shape[1],
        saturated_home_settings=((counts == 0) | (counts == COPIES))
        .sum(axis=(0, 1))
        .tolist(),
        invalid_ages={
            name: (np.flatnonzero(~np.isfinite(paths[name])) + 1).tolist()
            for name in ("free", "biased")
        },
        all=_panel(paths, start, end, axis, yes),
        long=_panel(paths, start[long], end[long], axis[long], yes[long]),
    )
