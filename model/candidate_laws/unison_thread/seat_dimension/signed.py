"""Sharp close panels, a central clock, and the previously timed moving route."""

from itertools import combinations
from pathlib import Path
import json
import sys

import numpy as np
from scipy.optimize import minimize

from ..clock_past import centre, dimension, order
from ..seat_clock import clock, support
from ..seat_radar import read as radar

HERE = Path(__file__).parent
SOURCES = {
    "1973001": [(6, 1030), (9, 868), (6, 493), (4, 965), (12, 168), (13, 100)],
    "1963001": [(19, 94), (19, 613), (20, 1275), (21, 367), (17, 911), (25, 756)],
}


def search(key):
    from ..clock_past import hill, mixed

    h, t, y = clock.read(key)
    events, rel = mixed.panel(h, dict(sign=y, labels=t["lab"]), "contacts")
    count, best, ids = hill.maximize(rel, 192, False)
    return count, best, [events[i] for i in ids]


def census(h, lab, anchors):
    edges, groups = order.earliest(h, lab)
    masks = np.zeros(lab.shape[:2], np.uint8)
    for direction in (1, -1):
        state = np.zeros(len(h["faces"]), np.uint8)
        for t in range(1, len(lab) + 1) if direction > 0 else range(len(lab), 0, -1):
            masks[t - 1] |= state
            for k, (u, j) in enumerate(anchors):
                if t == u:
                    state[j] |= 1 << k
            if direction > 0 and t == len(lab):
                break
            for group in groups[t] if direction > 0 else reversed(groups[t - 1]):
                i, j = edges[group].T
                state[i] = state[j] = state[i] | state[j]
    if not (masks[-1] == (1 << len(anchors)) - 1).all():
        raise ValueError("remaining suffix unresolved")
    return masks


def choose(masks, y, anchors):
    viable = y != 0
    for t, j in anchors:
        if not viable[t - 1, j]:
            raise ValueError("unsigned source")
        viable[t - 1, j] = False
    lookup = masks[: len(y)]
    counts = np.bincount(lookup[viable], minlength=64)
    missing = np.setdiff1d(np.arange(64), np.flatnonzero(counts))
    remain = np.ones_like(masks, bool)
    remain[: len(y)] &= ~viable
    for t, j in anchors:
        remain[t - 1, j] = False
    test = {}
    for value in missing:
        cases = np.argwhere(remain & (masks == value))
        test[str(value)] = dict(
            number=len(cases),
            first=(cases[0] + [1, 0]).tolist() if len(cases) else None,
        )
    for ids in combinations(range(6), 5):
        bits = (lookup[:, :, None] >> np.array(ids)) & 1
        short = bits @ (1 << np.arange(5))
        queries = [np.argwhere(viable & (short == i)) for i in range(32)]
        if not all(map(len, queries)):
            continue
        selected = [anchors[i] for i in ids] + [
            (int(q[0, 0]) + 1, int(q[0, 1])) for q in queries
        ]
        return dict(
            sharp=int((y != 0).sum()),
            patterns=int(sum(counts > 0)),
            other_closes=test,
            five=list(ids),
        ), selected
    raise ValueError("no five source set")


def prepare(key, wide=False):
    h, lab, stop = radar.packet(key)
    info, tape, y = clock.read(key)
    anchors = SOURCES[key]
    masks = census(h, lab, anchors)
    meta, points = choose(masks, y, anchors)
    if wide:
        viable = y != 0
        for t, j in anchors:
            viable[t - 1, j] = False
        queries = [np.argwhere(viable & (masks[:stop] == i)) for i in range(64)]
        points = anchors + [(int(q[0, 0]) + 1, int(q[0, 1])) for q in queries if len(q)]
    route, first, _ = support.SPANS[key][0]
    row = next(r for r in clock.routes(info, tape["lab"]) if r["origin"] == route)
    tail = [(i, row["closes"][i]) for i in range(first, row["t"])]
    tail.append((row["t"], row["j"]))
    if row["ambiguous"] or not y[tail[-1][0] - 1, tail[-1][1]]:
        raise ValueError("uncertified hand")
    both = points + [p for p in tail if p not in points]
    rel = dimension.causal(both, order.earliest(h, lab))
    if not wide:
        dimension.validate(rel[:37, :37])
    brackets = radar.brackets(h, lab)
    pf = np.array([brackets[t, j] for t, j in both], int)
    if (pf[:, 1] > len(lab)).any():
        raise ValueError("missing upper brackets")
    receipt = json.loads((radar.SOURCE / radar.PINS[key][2]).read_bytes())["cases"][key]
    meta.update(
        axis=receipt["writes"],
        sources=anchors,
        tail=tail,
        events=[[t, j, int(y[t - 1, j])] for t, j in both],
        bounds=pf.tolist(),
    )
    off = np.array([j != 0 for _, j in both])
    meta.update(
        off_axis=np.flatnonzero(off).tolist(), core=int(off[: len(points)].sum())
    )
    return meta, rel[np.ix_(off, off)], pf[off]


def fit(rel, pf, size):
    rng = np.random.default_rng(166020)
    p, f = pf.T
    for trial in range(12):
        x = rng.normal(size=(len(rel), 4))
        x[:, 0] = (p + f) / 2
        x[:, 1:] *= ((f - p - 1) / (2 * np.linalg.norm(x[:, 1:], axis=1)))[:, None]
        for margin in (0.05, 0.005, 0.0005):
            loss = centre.energy(rel, pf, margin, size=size)
            r = minimize(
                loss,
                x.ravel(),
                method="L-BFGS-B",
                jac=True,
                options=dict(maxiter=2200, maxcor=24, ftol=1.0e-14, gtol=1.0e-9),
            )
            x = r.x.reshape(-1, 4)
            if r.fun < 0.05 * margin**2:
                table = np.rint(x * centre.GRID).astype(int).tolist()
                gap = centre.validate(table, rel, pf, size=size)
                return dict(
                    grid=centre.GRID,
                    attempt=trial + 1,
                    coordinates=table,
                    min_abs_square=int(gap),
                )


def generate(key):
    meta, rel, pf = prepare(key)
    for name, n in [("small", meta["core"]), ("moving", len(rel))]:
        solution = fit(rel[:n, :n], pf[:n], meta["axis"])
        N = meta["axis"] + n
        meta[name] = dict(events=N, pairs=N * (N - 1) // 2, fit=solution)
    return meta


if __name__ == "__main__":
    if "--search" in sys.argv:
        for key in SOURCES:
            print(key, search(key))
    elif "--wide" in sys.argv:
        for key in SOURCES:
            meta, rel, pf = prepare(key, wide=True)
            print(key, fit(rel, pf, meta["axis"]))
    else:
        print(json.dumps({key: generate(key) for key in SOURCES}, indent=1))
