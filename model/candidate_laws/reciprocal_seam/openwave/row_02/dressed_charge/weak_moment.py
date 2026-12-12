"""Interfere two orders of charge comparisons on A's entire lowest angular line."""

from functools import cache
import json
from math import log, sin, pi, sqrt

import numpy as np

from . import orbital_current as cur, weak_angular as angular, weak_zero as source

w = source.w
SEED = 79044661258020
TRIALS = 2**50
AXIS = 10
OTHER = 0


def copies(words, basis):
    """Lift four pair columns without assuming the spectators remain uniform."""
    mat = np.zeros((12, 12, 4))
    for (x, y), v in zip(w.PAIRS, basis, strict=True):
        mat[x, y] = mat[y, x] = v
    i = np.nonzero(words == 1)[1]
    j, k = np.nonzero(words == 2)[1].reshape(-1, 2).T
    ds = np.nonzero(words == 3)[1].reshape(-1, 5).T
    a = 2*mat[j, k]-mat[i, j]-mat[i, k]
    b = sum(2*mat[d, i]-mat[d, j]-mat[d, k] for d in ds)
    u = mat[i, j]+mat[i, k]+mat[j, k]
    r = sum(mat[d, i]+mat[d, j]+mat[d, k] for d in ds)
    s = sum(mat[d, e] for pos, d in enumerate(ds) for e in ds[:pos])
    return np.linalg.qr(np.column_stack([a, 9*b-5*a, u, r, s]), mode="reduced")[0]


def rows():
    """Path analyser settings from the two bearing charts alone."""
    slow, fast = cur.frames()
    x, z = slow[AXIS], slow[OTHER]
    y = z-(x@z)/(x@x)*x
    data = np.array([x, y, z, fast[AXIS]])
    return data/np.linalg.norm(data, axis=1, keepdims=True)


@cache
def operators():
    """Output of each marked swap on the full word bank, before line selection."""
    h, odd, z = w.chamber()
    p = (odd+(10*odd-h@odd)/sqrt(10))/60
    basis = np.linalg.eigh(p)[1][:, -4:]
    words = angular.inventory()
    columns = copies(words, basis)
    rate, low, _ = source.launch("prepared")
    incoming = np.repeat(z@low, 126)/sqrt(66*126)
    prob = float(np.vdot(incoming, incoming).real)
    start = columns.T@incoming/sqrt(prob)
    if abs(np.linalg.norm(start)-1) > 1e-12:
        raise ArithmeticError("Source escaped the selected line")
    powers = 4**np.arange(12, dtype=np.int64)
    keys = words@powers
    order = keys.argsort()
    sorted_keys = keys[order]
    n = (words >= 2).astype(int)
    out = np.zeros((4, *columns.shape))
    weights = rows()/sqrt(len(cur.EDGES))
    for (i, j), row in zip(cur.EDGES, weights.T, strict=True):
        dest = keys+(words[:, j]-words[:, i])*(powers[i]-powers[j])
        swap = order[np.searchsorted(sorted_keys, dest)]
        dark = (n[:, i]-n[:, j])[:, None]*columns[swap]
        for x, weight in zip(out, row, strict=True):
            x += weight*dark
    projected = columns.T@out
    # The unfiltered order has one final projection. Each dark map is skew.
    bypass = -out[1].T@out[0]
    return start, rate*prob, projected, bypass


def fringe(left, right, incoming, marked=False):
    """Both orders reach the last line flag. Keep the final weak reading too."""
    u, v = left@incoming, right@incoming
    rates = np.array([[np.linalg.norm(x[:8])**2, np.linalg.norm(x[8:])**2]
                      for x in ((u+v)/2, (u-v)/2)])
    if marked:
        rates[:] = rates.sum(axis=0)/2
    return rates


def settings():
    _, _, (x, y, oblique, fast), skip = operators()
    yield "perpendicular", y@x, x@y, False
    yield "parallel", x@x, x@x, False
    yield "oblique", oblique@x, x@oblique, False
    yield "two_charts", fast@x, x@fast, False
    yield "order_copy", y@x, x@y, True
    yield "no_middle", skip, skip.T, False
    # Change every internal exchange gain at the same calibrated duration.
    # In the difference port only the swap survives. Its phase is common.
    for name, gain in (("half_gain", .5), ("parked", 0.)):
        factor = sin(pi*gain/2)**2
        yield name, factor*y@x, factor*x@y, False


def run():
    start, rate, _, _ = operators()
    rng = np.random.default_rng(SEED)
    data = {}
    for name, left, right, marked in settings():
        probs = fringe(left, right, start, marked)
        prepared = int(rng.binomial(TRIALS, rate))
        counts = rng.multinomial(prepared, [*probs.flat, 1-probs.sum()])
        accepted = int(counts[:4].sum())
        item = dict(prepared=prepared, counts=counts.tolist(), accepted=accepted,
                    success=float(probs.sum()))
        if accepted:
            bright = int(counts[:2].sum())/accepted
            radius = sqrt(log(64/.01)/(2*accepted))+1e-9
            item.update(bright=bright, radius=radius)
        data[name] = item
    return dict(seed=SEED, trials=TRIALS, source=rate, data=data)


if __name__ == "__main__":
    print(json.dumps(run(), allow_nan=False, indent=2))
