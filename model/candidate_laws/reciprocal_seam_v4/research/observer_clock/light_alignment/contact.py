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


def audit(records, offsets, stride):
    clean, phase, scores = paired(records)
    width = int(abs(clean-2*records).max())
    channels = a.CHANNELS["both"]
    _, raw = a.align(*a.windows(records, offsets, stride), channels)
    matches, _ = a.align(*a.windows(clean, offsets, stride), channels, exact=True)
    nearby = [(a.OPTIONS[i], a.OPTIONS[j]) for i, j in np.argwhere(raw <= 3*width)]
    correct = ((offsets[0], stride), (offsets[1], stride))
    if correct not in matches or correct not in nearby:
        raise ValueError("Lost true alignment")
    return dict(left_idle_start=phase, idle_max_micro=scores, width_half_micro=width,
                pooled=matches, possible=len(nearby),
                cadence=sorted({(v, w) for (_, v), (_, w) in nearby}))
