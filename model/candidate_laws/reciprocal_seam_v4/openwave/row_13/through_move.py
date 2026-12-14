"""Exact obstruction to a singlet division at the crossing vacancy. Two controls."""

import json
from hashlib import sha256
from pathlib import Path

import numpy as np

from . import mobility_probe_round as r

m = r.m
f = m.f
OUT = Path(__file__).with_suffix(".json")


def admits(v, h):
    """Do not resolve any colour. Equal labels mean one even pair."""
    left = [a for a in v[:h] if a < 4]
    return len(left) in (0, 6) or (len(left) == 3 and len(set(left)) == 3)


def paths(reverse):
    w = f.guide("N")[0]
    holes = m.track(9)
    start = w[m.words(w, 0 if reverse else 9)].copy()
    start[start >= 4] = 4
    start[start == 1] = np.tile([1, 1, 2, 2, 3, 3], len(start))
    states = set(map(tuple, start))
    assert len(states) == 12
    out = []
    for j in range(13, 7, -1) if reverse else range(1, 9):
        for e in f.s.LAYERS[(j + 1) % 4]:
            states |= {x[:e] + (x[e + 1], x[e]) + x[e + 2 :] for x in states}
        stop = j - int(reverse)
        h = holes[stop]
        states = {x for x in states if x[h] == 0}
        assert states and not any(admits(x, h) for x in states)
        out.append([stop, h, len(states)])
    return out


def select(x, mask):
    return tuple(z.multiply(mask[:, None]).tocsr() for z in x)


def monitor(w, steps, h):
    # With positive ends the only split is two alternating determinants.
    # In whole_sweep's basis that is coordinate 1, just after the even ray.
    for k in (0, 1, 3, 4):
        assert f.signs()[k][1, 1] == -f.F
    edge, _, tail, triple = f.a.cuts.masks(w)
    determinant = np.arange(12600) % 5 == 1
    if h == 9:
        split = np.repeat(~edge, 5) | determinant
    else:
        split = np.repeat(tail, 5) | (np.repeat(triple, 5) & determinant)
    holes = m.track(h)
    n = len(holes) - 1
    rows = [steps[(j + 2) % 4] for j in range(n)]
    backward = [r.launch(w, 9 - h)]
    for j in range(n - 1, 0, -1):
        t = f.apply([[f.adj(a) for a in rows[j][::-1]]], backward[-1])
        backward.append(select(t, np.repeat(w[:, holes[j]] == 0, 5)))
    x = r.launch(w, h)
    hits = []
    for j in range(1, n):
        y = f.apply([rows[j - 1]], x)
        active = np.repeat(w[:, holes[j]] == 0, 5)
        hit = r.dot(backward[-j], select(y, active & split))
        if any(a or b for a, b in hit):
            hits.append([j, hit])
        x = select(y, active & ~split)
    return dict(
        first_yes=hits,
        no=r.dot(backward[0], f.apply([rows[-1]], x)),
    )


def read():
    raw = m.OUT.read_bytes()
    chart = f.s.wiring()
    base = json.loads(raw)
    assert all(base[k] == v for k, v in chart.items())
    data = dict(
        **chart,
        source=sha256(raw).hexdigest(),
        companion=base["companion"],
        unit=m.Q,
        forward=paths(False),
        backward=paths(True),
    )
    for name in "NP":
        layout = f.guide(name)
        steps = [list(f.layer(layout, row)) for row in f.s.LAYERS]
        data[name] = [monitor(layout[0], steps, h) for h in (9, 0)]
    return data


if __name__ == "__main__":
    import re

    raw = json.dumps(read(), indent=2)
    OUT.write_text(
        re.sub(r"\[\s*-?\d+,\s*-?\d+\s*\]", lambda x: json.dumps(json.loads(x[0])), raw)
        + "\n"
    )
