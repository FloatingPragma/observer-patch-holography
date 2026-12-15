"""Check the stop ambiguity when idle endpoints keep their occupation."""

import numpy as np

from . import alignment as a


def paired(records):
    """Return one exactly conserving alternative in half-millionths.

    Choose the better of the two opposite idle phases on the full curves.
    This is a retrospective sensitivity control, outside the blind fit.
    """
    jump = np.abs(np.diff(records[[0, 2]], axis=1))
    by_phase = jump.reshape(2, 120, 2, 2).max(axis=(1, 3))
    scores = [max(by_phase[0, u], by_phase[1, 1-u]) for u in (0, 1)]
    if scores[0] == scores[1]:
        raise ValueError("Unresolved contact phase")
    left = int(scores[1] < scores[0])
    clean = 2*records
    for end, phase in ((0, left), (2, 1-left)):
        start = np.arange(phase, 240, 2)
        mean = records[end, start]+records[end, start+1]
        clean[end, start] = mean
        clean[end, start+1] = mean
    clean[1] = -clean[0]-clean[2]
    return clean, left, list(map(int, scores))


def end_budget(first, last):
    """Uniform half-unit allowance from two complete local end runs, with no central data."""
    bound = int(max(a.TOL))
    for curve in (first, last):
        diff = abs(np.diff(curve, axis=0))
        bound += min(int(diff[parity::2].max()) for parity in (0, 1))
    return bound


def audit(records, offsets, stride, *, use_ends=False):
    clean, phase, scores = paired(records)
    width = int(abs(clean-2*records).max())
    if use_ends:
        width = end_budget(records[0], records[2])
        if abs(clean-2*records).max() > width:
            raise ValueError("Endpoint allowance does not cover this control")
    channels = a.CHANNELS["both"]
    _, raw = a.align(*a.windows(records, offsets, stride), channels)
    matches, _ = a.align(*a.windows(clean, offsets, stride), channels, exact=True)
    nearby = [(a.OPTIONS[i], a.OPTIONS[j]) for i, j in np.argwhere(raw <= 3*width)]
    correct = ((offsets[0], stride), (offsets[1], stride))
    if correct not in matches or correct not in nearby:
        raise ValueError("Lost true alignment")
    return dict(left_idle_start=phase, idle_max_micro=scores, width_half_micro=width,
                pooled=matches, possible=nearby,
                cadence=sorted({(v, w) for (_, v), (_, w) in nearby}))


def choose(left, right, candidates, width):
    """Pick a single intervening packet using endpoint predictions alone."""
    if len(candidates) < 2 or any(v != 2 or w != 2 for (_, v), (_, w) in candidates):
        raise ValueError("Require competing double-stride assignments")
    times = np.arange(63, 94, 2)
    forecast = np.array([-left[x+times]-right[y+times] for (x, _), (y, _) in candidates])
    i, j = np.triu_indices(len(candidates), 1)
    difference = abs(forecast[i]-forecast[j])
    separation = difference.max(axis=2).min(axis=0)
    selected = int(separation.argmax())
    # Residual in half-millionths. Each prediction box includes all three homes.
    margins = 2*difference[:, selected]-2*(a.TOL+3*width)
    return int(times[selected]), forecast[:, selected], int(margins.max(axis=1).min())


def extra(records, offsets, audit_result):
    width = audit_result["width_half_micro"]
    candidates = audit_result["possible"]
    left = records[0, a.START-offsets[0]:]
    right = records[2, a.START-offsets[1]:]
    n, forecast, margin = choose(left, right, candidates, width)
    clean, _, _ = paired(records)
    targets = (2*records[1, a.START+n], clean[1, a.START+n])
    accepted = []
    for middle in targets:
        ok = (abs(2*forecast-middle) <= a.TOL+3*width).all(axis=1)
        accepted.append([candidates[j] for j in np.flatnonzero(ok)])
    return dict(stop=n, margin_half_micro=margin, accepted=accepted)
