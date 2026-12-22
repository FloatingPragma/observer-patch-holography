"""Prediction from sealed contacts, adjacency and echo displays excluding movement."""

import numpy as np
from collections import Counter
from model.candidate_laws.chime.sphere import _codes
from model.candidate_laws.unison.candidate import appointments
from .meters import OPEN, OTHER, CLOSE, BIRTH, require, SIZE
from .observe import observe


def contacts(info):
    tape = _codes(info)
    peers = info["partners"]

    def cross(i, k):
        j = peers[i][k % 3]
        return j, k // 3 * 3 + peers[j].index(i)

    def before(i, k, s):
        count = 1
        while k:
            k -= 1
            q = int(tape[i, k])
            require(q // 3 % 3 == s, "bad backtrack")
            u, v = q // 27, q // 9 % 3
            if u == v:
                break
            if u != s:
                require(v == s and u == 1, "lost defect")
                count += 1
                i, k = cross(i, k)
        return count

    for i, k in zip(*np.where(tape == 58)):
        i, k = int(i), int(k)
        j, p = cross(i, k)
        require(tape[j, p] == 22, "missing strict partner")
        yield k // 3, i, j, before(i, k, 2), before(j, p, 0)


def marks(lab):
    # No incoming or exiting charge, cycle or launch meter crosses this boundary.
    u = lab[:, :, OPEN].max(axis=0).astype(np.int64)
    g = lab[:, :, OTHER].max(axis=0).astype(np.int64) - u
    require(min(g) > 0, "missed hand")
    d = lab[:, :, CLOSE].astype(np.int64) - u[None, :]
    require(not np.any(d % g[None, :]), "display resolution")
    return d // g[None, :]


def locations(graph, source, target, alt):
    at, via = source, target
    path = [at, via]
    turn = -1 if alt == "opposite" else 1
    while True:
        on = graph[via]
        k = on.index(at)
        at, via = via, on[(k + turn) % 3]
        if alt != "clockwise":
            turn = -turn
        if (
            at == source
            and via == target
            and (alt == "clockwise" or len(path) % 2 == 1)
        ):
            return np.array(path[:-1])
        path.append(via)
        require(len(path) <= 6 * len(graph) + 1, "unclosed")


def calculate(info, display, launches, mode):
    graph = info["neighbors"]
    q = np.zeros(display.shape, int)
    if mode == "cancel":
        return q
    for t, i, j, a, b in launches:
        times = display[t:, i] - display[t, i]
        if mode == "swap":
            a, b = b, a
        if mode == "unit":
            a = b = 1
        k, h = np.divmod(times, a + b)
        forward = k * a + np.minimum(a, h)
        backward = k * b + np.maximum(0, h - a)
        road = locations(graph, i, j, mode)
        locations_t = road[(forward - backward) % len(road)]
        if mode == "fixed":
            locations_t[:] = i
        q[np.arange(t, len(display)), locations_t] += 1
        q[t:, j] -= 1
    return q


def evaluate(info, table):
    display = marks(table["lab"][:, :, :4].copy())
    launches = list(contacts(info))
    q = calculate(info, display, launches, "live")
    _, order, slot, _, _ = appointments(info)
    i, j = np.array(order).T
    home = _codes(info)[:, 2::3].T.astype(int) // 3 % 3 - info["initial_loads"]
    results = {}
    for mode in ("cancel", "fixed", "swap", "opposite", "clockwise", "unit"):
        alt = calculate(info, display, launches, mode)
        v = q - alt
        c = v[:, i] - v[:, j]
        delta = int(np.sum(v * v))
        var = 3 * int(np.sum(c * c))
        seen = float(np.sum(c * table["close"][:, slot]) - np.sum(v * (home + alt)))
        results[mode] = [delta, var, seen]
    # Open only after the field predictions have been frozen.
    pulse = observe(info, table["lab"], impact=False)
    if pulse is None:
        return results, {}
    adj, dist, meetings, movements, starts, end = pulse
    require(
        sorted((int(display[t, i]), i) for t, i, j, a, b in launches) == starts,
        "missed birth",
    )
    answers = Counter()
    for t, i, j, a, b in launches:
        at = int(display[t, i])
        if meetings[at, i][0] == 1:
            h = i
            for k in range(min(end - at, a + b)):
                dest = movements[at + k, h]
                if not k:
                    require(dest.get(j) == 1, "chosen exit")
                h = next(iter(dest))
                size, short, full = meetings[at + k + 1, h]
                if size != 1:
                    break
                require(
                    short == (k + 1 == a) and full == (k + 1 == a + b), "wrong turn"
                )
                answers["checked"] += 1
                if short:
                    answers["short"] += 1
                if full:
                    answers["full"] += 1
        answers["born"] += 1
    actual = np.zeros_like(q)
    for t, i, j, a, b in launches:
        actual[t, i] += 1
        actual[t, j] -= 1
    when = display[:, 0]
    for (tm, x), calls in movements.items():
        z = int(np.searchsorted(when, tm + 1))
        for y, c in calls.items():
            actual[z, x] -= c
            actual[z, y] += c
    require(np.array_equal(q, actual.cumsum(axis=0)), "current mismatch")
    return results, answers


def describe(triples):
    d, v, m = np.sum(triples, axis=0)
    return dict(
        mean=d,
        variance=v,
        observed=m,
        zero=m / np.sqrt(v) if v else None,
        active=(m - d) / np.sqrt(v) if v else None,
        gain=d * (m - d / 2) / v if v else 0,
    )


def field(info, table):
    n = len(info["neighbors"])
    lab = table["lab"]
    rows = lab[:, :, 4 + n :].reshape(len(lab), n, -1, SIZE)
    arrivals = rows[:, :, :, 1:4].sum(axis=2)
    _, order, slot, _, _ = appointments(info)
    i, j = np.array(order).T
    adj = info["neighbors"]
    toward = arrivals[:, i, [adj[a].index(b) for a, b in order]]
    away = arrivals[:, j, [adj[b].index(a) for a, b in order]]
    traffic = toward - away
    codes = _codes(info).reshape(n, len(lab), 3)
    lower = codes[i, :, [info["partners"][a].index(b) for a, b in order]].T
    held = (lower == 58).astype(int) - (lower == 22).astype(int)
    # 2,0 -> 1,1 is code 58 and contributes a removed loss at the lower end.
    inc = np.zeros((len(lab), n), int)
    static = np.zeros_like(inc)
    for ix, (p, q) in enumerate(order):
        inc[:, p] += traffic[:, ix] + held[:, ix]
        inc[:, q] -= traffic[:, ix] + held[:, ix]
        static[:, p] += held[:, ix]
        static[:, q] -= held[:, ix]
    dm = inc.cumsum(axis=0)
    frozen = static.cumsum(axis=0)
    births = rows[:, :, :, BIRTH].sum(axis=2).cumsum(axis=0)
    neg = frozen - births
    require(
        np.all((dm - neg) >= 0)
        and np.all((dm - neg).sum(axis=1) == births.sum(axis=1)),
        "public current",
    )
    correction = codes[:, :, -1].T.astype(int) // 3 % 3 - info["initial_loads"]
    out = {}
    for k, alt in [("cancel", np.zeros_like(dm)), ("stay", frozen), ("minus", neg)]:
        v = dm - alt
        coeff = v[:, i] - v[:, j]
        effect = int(np.sum(v * v))
        obs = float(
            np.sum(coeff * table["close"][:, slot]) - np.sum(v * (correction + alt))
        )
        variance = 3 * int(np.sum(coeff * coeff))
        out[k] = dict(mean=effect, observed=obs, variance=variance)
    return out
