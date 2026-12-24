"""What can the tracked Loom charges pay for in the recorded field action?"""

import json
from math import sqrt

import numpy as np

from . import balance
from .connection import S
from .electric_track import green
from .latency import packet
from .law import BOOKINGS
from .load_signal import Visits


def returns(visits, first, position, sign):
    """Trace the one minority between openings. Remove each closed path as found."""
    stack = [position]
    route, loops = [], []
    for h in range(first*visits.M, (visits.T-1)*visits.M):
        i, j = visits.pair[h % visits.M]
        if position not in (i, j):
            continue
        a, b, x, y, _ = visits.raw[h]
        if position == j:
            i, j, a, b, x, y = j, i, b, a, y, x
        if a != 1+sign or b != 1:
            raise ValueError("broken minority path before loss")
        if x == a:
            continue
        if x != 1 or y != a:
            raise ValueError("unrecognized transfer")
        route.append((h//visits.M, visits.edge[h % visits.M]))
        position = j
        if j in stack:
            k = stack.index(j)
            loops.append(route[k:])
            del route[k:]
            del stack[k+1:]
        else:
            stack.append(j)
    return loops, route


def measure(mask, f, o, c):
    """Select whole transfers in the reports or an orthogonal current component."""
    j = mask*f
    norm = float((j*j).sum())
    return np.array([float((j*(2*o+f)).sum())/12,
                     float((j*(o+c)).sum())/12, norm])


def read(key):
    info, tape, _, f, o, c, *_ = packet(key)
    v = Visits(key)
    sign = -int(np.sign(np.sum(np.asarray(info["initial_loads"])-1)))
    start = np.vstack([np.asarray(info["initial_loads"]), np.asarray(v.ends[:-1])])-1
    ids = np.flatnonzero((start == sign).sum(axis=1) == 1)
    if not sign or not len(ids):
        return None
    t = int(ids[0])
    x = int(np.flatnonzero(start[t] == sign)[0])
    loops, route = returns(v, t, x, sign)
    closed = np.zeros_like(f)
    for loop in loops:
        for i, e in loop:
            closed[i, e] = 1
    if closed.sum() != sum(map(len, loops)) or (abs(f)*closed).sum() != closed.sum():
        raise ValueError("duplicated or missing crossing")
    D = balance.design(info)[0]
    if np.any((f*closed).sum(0) @ D.T):
        raise ValueError("open boundary on closed routes")
    # Include every continuing step of the lone interval. Keep its final loss separate.
    take = ((np.arange(v.T) >= t) & (np.arange(v.T) < v.T-1))[:, None]
    if not np.all((np.abs(start[t:]).sum(1) == abs(start[0].sum())+2)):
        raise ValueError("not a fixed population")
    G = green(D)
    potential = (f @ D.T) @ G
    cut = potential @ D
    curl = f-cut
    q = start-start[0]
    cut_price = float(np.sum((q[-1] @ G)*q[-1]-(q[t] @ G)*q[t])/12)
    return dict(writes=v.T, loops=len(loops), remaining=len(route), cut_price=cut_price,
                closed=measure(closed, f, o, c), continuing=measure(take, f, o, c),
                circulation=measure(take, curl, o, c),
                loss=measure((np.arange(v.T) == v.T-1)[:, None], f, o, c))


def combine(rows):
    out = dict(loops=sum(r["loops"] for r in rows),
               remaining=sum(r["remaining"] for r in rows),
               cut_price=sum(r["cut_price"] for r in rows))
    for name in ("closed", "continuing", "circulation", "loss"):
        source, midpoint, norm = sum(r[name] for r in rows)
        out[name] = dict(source=float(source), source_se=sqrt(norm/(36*S)),
                         midpoint=float(midpoint), midpoint_se=sqrt(norm/(72*S)),
                         squared=float(norm))
    return out


def run(level):
    data = {f"L{l}-{seed}": read(f"L{l}-{seed}") for l, seed in BOOKINGS if l == level}
    active = {k: v for k, v in data.items() if v is not None}
    longest = max(active, key=lambda k: active[k]["writes"])
    return dict(all=combine(active.values()),
                shorter=combine([v for k, v in active.items() if k != longest]),
                individual={k: combine([v]) for k, v in active.items()})


if __name__ == "__main__":
    print(json.dumps({l: run(l) for l in (1, 2)}, allow_nan=False, indent=2))
