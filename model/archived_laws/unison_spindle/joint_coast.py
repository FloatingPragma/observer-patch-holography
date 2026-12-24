"""Test the placement scale and the low clock frequency together on Spindle."""
from dataclasses import replace
import json
from math import log, pi

import numpy as np

from . import charged_flight, coast, free_turns
from .clock import LOW, RHO, chance


def short(paths, track, maximum=1):
    """Prune the exposure tree by ages, without reading the sign outcomes."""
    d, batches = paths
    keep = d["age"] <= maximum
    groups = []
    for ids, gates in batches:
        mask = keep[:len(ids)]
        if not mask.any():
            break
        groups.append((ids[mask], gates[mask]))
    legs = np.concatenate([g[0] for g in groups])
    rows, index = np.unique(legs//4, return_inverse=True)
    convert = 4*index+legs%4
    split = np.cumsum([len(g[0]) for g in groups])[:-1]
    sel = [(ids, x[1]) for ids, x in zip(np.split(convert, split), groups, strict=True)]
    left, right, gap = [v.reshape(-1, 4)[rows] for v in (track.left, track.right, track.gap)]
    # Only the departure segment carries the initial wait. Bound the total
    # variation by one initial wait and one period of optical offsets.
    check = np.zeros(keep.sum())
    counts = np.zeros_like(check)
    for ids, _ in sel:
        check[:len(ids)] += right.ravel()[ids]-left.ravel()[ids]
        counts[:len(ids)] += ids%4 == 0
    age = d["age"][keep]
    if not (np.allclose(check, age, atol=1.e-10, rtol=0.) and np.array_equal(counts, age)):
        raise ArithmeticError("wrong exposure times")
    panel = (d[keep], sel)
    reduced = replace(track, left=left[None], right=right[None], gap=gap[None])
    return panel, reduced


def cell(panel, compact, ref, low, high, start, end):
    y = (low+high)/2
    s = (start+end)/2
    r = (high-low)/2
    h = (end-start)/2
    u, du = compact.elapsed(s)
    p, ds, time = coast.propagate(panel, u, du, y, RHO*y)
    _, dx, _ = coast.propagate(panel, u, du, y, RHO*y, vary_rate=True)
    # Along a radius bound the first and second derivatives of the
    # centered phase generators. The norms add through the ordered gates.
    age = panel[0]["age"]
    speed = np.zeros(len(time))
    for ids, _ in panel[1]:
        speed[:len(ids)] += abs(du[ids])
    speed += .012*h*age
    v = RHO/2*(r*np.minimum(time+h*speed, age)+high*h*speed)
    a = RHO/2*(2*r*h*speed+high*.012*age*h*h)
    plus = panel[0]["plus"]
    den = np.where(plus, p, 1-p)+2*v*v+a+coast.ALLOWANCE
    sign = np.where(plus, 1., -1.)/den
    return float(np.log(ref/den).sum()-h*abs(ds@sign)-r*abs(dx@sign))


def cover(paths, track, turns=4, maximum=1, cutoff=100):
    if not (turns > 0 and 1.e-10 < track.floor <= 1 and maximum >= 1 and cutoff > 1):
        raise ValueError("invalid joint test")
    panel, compact = short(paths, track, maximum)
    ref = chance(panel[0], LOW, RHO*LOW)
    stack = [(0., 2*pi*turns, track.floor-1.e-10, 1.)]
    leaves = []
    while stack:
        box = stack.pop()
        value = cell(panel, compact, ref, *box)
        if value > log(cutoff)+1.e-6:
            leaves.append(value)
            continue
        a, b, x, y = box
        if max(b-a, y-x) < 1.e-5:
            return dict(open=box, lower=value, leaves=len(leaves))
        if (b-a)*.65 >= b*(y-x):
            m = (a+b)/2
            stack.extend([(m, b, x, y), (a, m, x, y)])
        else:
            m = (x+y)/2
            stack.extend([(a, b, m, y), (a, b, x, m)])
    return dict(signs=len(ref), lower=min(leaves), leaves=len(leaves))


def result(key):
    info, _, _ = charged_flight.delivery(key)
    free_turns.appointment(key, info)
    data, tracks = coast.prepare(key)
    for t in tracks:
        # The contracting chart can be considerably smaller.
        if t.floor < .995:
            yield dict(q=t.ratio, floor=t.floor, turns=4, **cover(data, t))
        t = replace(t, floor=max(.995, t.floor))
        yield dict(q=t.ratio, floor=t.floor, turns=79, **cover(data, t, turns=79))


if __name__ == "__main__":
    for key in charged_flight.bookings():
        if key.startswith("L2"):
            for row in result(key):
                print(json.dumps(dict(sphere=key, **row), allow_nan=False), flush=True)
