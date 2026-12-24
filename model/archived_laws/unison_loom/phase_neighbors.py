"""Immediate phase drift using both electric meters and independent adjacent labels."""

import json
from math import log

import numpy as np

from . import phase_step as step
from .phase_records import group

SCALES = (.15, .30, .45, .60)
SELECTORS = ("neighbors", "neighbors_gain", "previous_gain")
COUNT = 2400


def inputs(d, *, overweight_opening=False):
    # Each opening instrument has twice the closing variance. The opening
    # average and closing have equal precision. Retain the old weighting as a control.
    c, o = d.close[:-1], d.opening[1:]
    pooled = (c+2*o)/3 if overweight_opening else (c+o)/2
    before = step.prev(pooled)
    after = np.vstack((pooled[1:], np.zeros_like(pooled[:1])))
    middle = (before+after)/2
    gain = d.gains[:-1] @ d.C
    trace = d.doublet[1:]*d.doublet[:-1].conj()
    return trace, pooled/2, (middle, middle+gain/2, before+gain)


def envelope(v, e, use):
    """Lower bound on Z over each drift cell for one parity."""
    a, b = v[:, use], e[:, use]
    bottom = np.linalg.norm(a, axis=1)+np.linalg.norm(b, axis=1)
    top = np.maximum(0., abs(a.sum(axis=1))-b.sum(axis=1))
    return np.divide(top, bottom, out=np.zeros_like(top), where=bottom > 0)


def fair_tail(v, e, resolution=1024):
    """Upper bound on a two-sided conditional fair-sign tail across one cell."""
    size = len(v)
    norm = np.linalg.norm(v)
    if not norm:
        return 1.
    scale = resolution/norm
    z = abs(v)*scale
    q = np.rint(z).astype(int)
    target = scale*(abs(v.sum()) - 2*e.sum())-abs(q-z).sum()-1.e-6
    if target <= 0:
        return 1.
    below = int(np.ceil((target+q.sum())/2))
    # Each coefficient of prod(1 + X^q) fits in a base-2^(size+1) digit.
    # After removing the lower digits, evaluation modulo base-1 sums the rest.
    width = size+1
    counts = 1
    for degree in sorted(q.tolist()):
        counts += counts << (width*degree)
    hits = (counts >> (width*below)) % ((1 << width)-1)
    return 2*hits/(1 << size)


def ranges(keep):
    endpoints = np.flatnonzero(np.diff(np.r_[False, keep, False]))
    return np.linspace(-1., 1., len(keep)+1)[endpoints].reshape(-1, 2).tolist()


def intervals(z, alpha, trials):
    return ranges(z <= np.sqrt(2*log(2*trials/alpha)))


def run(series, count=COUNT, *, overweight_opening=False):
    rows = [inputs(d, overweight_opening=overweight_opening) for d in series]
    product = np.vstack([r[0] for r in rows])
    phase = np.vstack([r[1] for r in rows])
    parity = np.concatenate([np.arange(len(r[0])) % 2 for r in rows])
    panels = {k: step.masks(series, k) for k in ("all", "omit_longest", "through24", "after24")}
    scores = {k: np.zeros(count) for k in panels}
    trials = 2*len(SELECTORS)*len(SCALES)
    for i in range(len(SELECTORS)):
        weight = np.vstack([r[2][i] for r in rows])
        for scale in SCALES:
            z = product*np.sin(scale*weight)
            v, e = step.cells(z, phase, -1., 1., count)
            if SELECTORS[i] == "neighbors_gain" and scale == .15:
                test = v[:, parity == 0], e[:, parity == 0]
            for k, take in panels.items():
                for label in (0, 1):
                    bound = envelope(v, e, (parity == label) & take)
                    np.maximum(scores[k], bound, out=scores[k])
    result = {
        k: dict(pairs=int(product.shape[1]*panels[k].sum()),
                separate=intervals(s, .05, trials),
                four_panels=intervals(s, .05/4, trials))
        for k, s in scores.items()
    }
    # Refine only the full panel's remaining reversed cells. This statistic
    # already belongs to the 24 channels above. Both bounds concern the same
    # fair-sign tail. Reuse the four-panel threshold and keep both results.
    if all(d.key.startswith("L2-") for d in series):
        limit = .05/(4*trials)
        keep = scores["all"] <= np.sqrt(2*log(2/limit))
        indices = np.flatnonzero(keep & (np.arange(count) < count//2))
        tails = [fair_tail(test[0][i], test[1][i]) for i in indices]
        keep[indices] &= np.array(tails) >= limit
        result["reversed_check"] = dict(
            cells=len(tails), maximum_tail=max(tails, default=None),
            per_channel=limit, full_panel=ranges(keep))
    return result


if __name__ == "__main__":
    second = group(2)
    print(json.dumps({"L1": run(group(1)), "L2": run(second),
                      "L2_control": run(second, overweight_opening=True)}, indent=2))
