"""Reconstruct charge paths from both endpoints in each local slot order."""

import numpy as np

from ...chime import sphere
from ...unison_loom import reader
from ...unison_spindle.three_station.cycles import work as past


def arrangements(log, partners):
    mesh = reader.layout(log)
    times = log["passes"]
    if partners.shape != (times, mesh.n, 3):
        raise ValueError("missing appointments")
    if not np.all(np.sort(partners, axis=2) == np.sort(log["neighbors"], axis=1)):
        raise ValueError("different neighborhood")
    lo, hi = mesh.pair.T
    left = (partners[:, lo, :] == hi[None, :, None]).argmax(2)
    right = (partners[:, hi, :] == lo[None, :, None]).argmax(2)
    code = sphere._codes(log).reshape(mesh.n, times, 3).astype(int)
    ticks = np.arange(times)[:, None]
    lhs = code[lo, ticks, left]
    r = code[hi, ticks, right]
    u, v, x, y = lhs // 27, lhs // 9 % 3, lhs // 3 % 3, lhs % 3
    if not np.array_equal(27 * v + 9 * u + 3 * y + x, r):
        raise ValueError("inconsistent endpoints")
    if times:
        if not np.array_equal(code[:, 0, 0] // 27, log["initial_loads"]):
            raise ValueError("incorrect opening")
        serialized = code.reshape(mesh.n, -1)
        if not np.array_equal(serialized[:, :-1] // 3 % 3, serialized[:, 1:] // 27):
            raise ValueError("load discontinuity")
        if not np.array_equal(serialized[:, -1] // 3 % 3, log["final_loads"]):
            raise ValueError("incorrect closing")
    return mesh, left, right, u, v, x


def follow(log, partners):
    mesh, left, right, u, v, x = arrangements(log, partners)
    a, b = mesh.pair.T
    paths = []
    live = {}

    def begin(h, q):
        live[h] = dict(sign=int(q), events=[])
        paths.append(live[h])

    for i, q in enumerate(log["initial_loads"]):
        if q != 1:
            begin(i, q - 1)
    for t in range(log["passes"]):
        progress = np.zeros(mesh.n, int)
        active = (u[t] != 1) | (v[t] != 1)
        while progress.min() < 3:
            ready = (progress[a] == left[t]) & (progress[b] == right[t])
            if not ready.any():
                raise ValueError("cyclic appointment order")
            for idx in np.flatnonzero(ready & active):
                i, j = int(a[idx]), int(b[idx])
                old, other, new = int(u[t, idx]), int(v[t, idx]), int(x[t, idx])
                if old == 1:
                    i, j, old, other, new = j, i, other, old, old + other - new
                if live[i]["sign"] != old - 1:
                    raise ValueError("inconsistent mark")
                if other != 1:
                    if live[j]["sign"] != other - 1:
                        raise ValueError("inconsistent meeting")
                    del live[i], live[j]
                    if other == old:
                        begin(i, old - 1)
                        begin(j, old - 1)
                    continue
                if j in live or new not in (old, 1):
                    raise ValueError("invalid transfer")
                dest = j if new == 1 else i
                tag = live.pop(i)
                tag["events"].append((t + 1, int(idx), i, j, dest))
                live[dest] = tag
            progress[a[ready]] += 1
            progress[b[ready]] += 1
    if {i: p["sign"] for i, p in live.items()} != {
        i: q - 1 for i, q in enumerate(log["final_loads"]) if q != 1
    }:
        raise ValueError("missing final load")
    return paths, mesh, x - u


def masks(log, partners):
    paths, mesh, flux = follow(log, partners)
    hold = [trip for p in paths for trip in past.returns(p, len(flux))]
    whole = [trip for p in paths for trip in past.returns(p, len(flux), whole=True)]
    back = [trip for trip in hold if len(trip[-1]) == 2]
    return mesh, flux, dict(hold=hold, whole=whole, reverse=back)


def selected(flux, mesh, trips):
    F = np.zeros(flux.shape)
    for _, _, _, moves in trips:
        for t, e, f in moves:
            if not (1 < t < len(F) and flux[t - 1, e] == f and F[t - 1, e] == 0):
                raise ValueError("wrong or duplicate move")
            F[t - 1, e] = f
    a, b = mesh.pair.T
    net = F.sum(axis=0)
    if np.any(np.bincount(a, net, mesh.n) != np.bincount(b, net, mesh.n)):
        raise ValueError("open return")
    return F
