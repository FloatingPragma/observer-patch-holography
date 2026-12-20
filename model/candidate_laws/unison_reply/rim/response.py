"""Which single-read changes reach an external instrument in a full settlement?"""

from collections import Counter
import json

import numpy as np
from scipy.special import ndtr

from .. import forecast, front, packet
from . import ordinary


def ranks(info, t, h, w, a, s):
    """Use only the active prefix through a. Repeat the local stable sort."""
    index = forecast.edges(info)
    load = w[a, :, -1] // 3 % 3
    sign = h[a].copy()
    sign[s] *= -1

    def score(i, j):
        d = int(load[i] - load[j])
        c = t["close"][a, index[min(i, j), max(i, j)]] * (1 if i < j else -1)
        return d * c - abs(d) * (1 + int(sign[i]) + int(sign[j])) / 2

    return np.array(
        [
            sorted(row, key=lambda j: -score(i, j))
            for i, row in enumerate(info["partners"])
        ]
    )


def first(mask):
    ids = np.flatnonzero(mask)
    return int(ids[0]) + 1 if ids.size else None


def remote(a, b, wa, wb, n, mesh, delta):
    """Report first independent local field comparison, excluding first transfer endpoints."""
    i, t, h = a
    _, u, g = b
    endpoints = sorted(set(mesh.pair[delta != 0].flatten().tolist()))
    blind = np.cumprod(
        (
            (wa[:n] == wb[:n]).all(-1)
            & (t["lab"][:n] == u["lab"][:n]).all(-1)
            & (h[:n] == g[:n])
        ),
        axis=0,
    ).astype(bool)
    blind[:, endpoints] = False
    differences = []
    for site in range(20):
        es = np.flatnonzero((mesh.pair == site).any(1))
        dc = u["close"][:n, es] - t["close"][:n, es]
        dr = u["rate"][:n, i["faces"][site]] - t["rate"][:n, i["faces"][site]]
        diff = np.column_stack([dc, dr.reshape(n, -1)])
        distance = np.linalg.norm(diff, axis=1)
        when = first(blind[:, site] & (np.max(np.abs(diff), axis=1) > 1e-9))
        if when:
            d = float(distance[when - 1] / np.sqrt(6))
            differences.append(
                dict(
                    write=when,
                    site=site,
                    edges=es.tolist(),
                    corners=i["faces"][site],
                    endpoints=endpoints,
                    contrast=diff[when - 1].tolist(),
                    sigma_distance=d,
                    # Null vs shifted difference of two independent readings.
                    # See forecast.py for the single and paired assignments.
                    fresh_success=float(ndtr(d / 2)),
                )
            )
    return min(differences, key=lambda r: (r["write"], r["site"]), default=None)


def compare(job, arm, other):
    key, a, s, _, _, _ = job
    i, t, h = arm
    j, u, g = other
    for k in ("ballots", "partners", "faces", "neighbors", "initial_loads"):
        if i[k] != j[k]:
            raise ValueError("different openings")
    wa, wb = front._words(i), front._words(j)
    n = min(len(h), len(g))
    for k in t:
        if not np.array_equal(t[k][: a + 1], u[k][: a + 1]):
            raise ValueError("changed prefix")
    np.testing.assert_array_equal(wa[: a + 1], wb[: a + 1])
    if (
        not np.array_equal(h[:a], g[:a])
        or g[a, s] == 0
        or not np.array_equal(np.delete(h[a], s), np.delete(g[a], s))
    ):
        raise ValueError("different read")
    if h[a, s] == g[a, s]:
        return dict(flipped=False)
    predicted = ranks(i, t, h, wa, a, s)
    np.testing.assert_array_equal(predicted, u["lab"][a + 1])
    order = not np.array_equal(predicted, t["lab"][a + 1])
    signs = h[:n].copy()
    signs[a, s] *= -1
    same = (
        len(h) == len(g)
        and i == j
        and np.array_equal(signs, g)
        and all(np.array_equal(t[k], u[k]) for k in t)
    )
    if not order and not same:
        raise ValueError("later change after identical order")
    mask = first(np.any((h[:n] != 0) != (g[:n] != 0), axis=1))
    mesh = front.field.layout(i)
    gain_a = front._gains(mesh, wa[:n], t["lab"][:n])
    gain_b = front._gains(mesh, wb[:n], u["lab"][:n])
    delta = gain_b - gain_a
    f = first((delta != 0).any(1))
    meter = first((abs(u["close"][:n] - t["close"][:n]) > 1.0e-9).any(1))
    loop = first((abs(u["rate"][:n] - t["rate"][:n]) > 1.0e-9).any((1, 2)))
    result = dict(
        flipped=True,
        order=order,
        same_except_sign=same,
        active=[len(h), len(g)],
        mask=mask,
        first_gain=f,
        first_meter=meter,
        first_loop=loop,
        remote=None,
    )
    if f:
        dv = delta[f - 1]
        result["delta"] = {str(e): int(dv[e]) for e in np.flatnonzero(dv)}
        difference = u["close"][f - 1] - t["close"][f - 1]
        result["error"] = float(max(abs(difference - dv)))
        result["remote"] = remote(arm, other, wa, wb, n, mesh, dv)
    return result


def report():
    cases = {}
    totals = Counter()
    for job, arm, other in ordinary.load():
        key = ordinary.name(job)
        r = compare(job, arm, other)
        cases[key] = r
        totals.update(["all", "flipped" if r["flipped"] else "miss"])
        if not r["flipped"]:
            continue
        for field in (
            "order",
            "same_except_sign",
            "mask",
            "first_gain",
            "first_meter",
            "first_loop",
            "remote",
        ):
            if r[field]:
                totals[field] += 1
        if r["active"][0] != r["active"][1]:
            totals["stop"] += 1
        if r["first_gain"] == job[1] + 2:
            totals["immediate_gain"] += 1
        if r["first_gain"] and r["first_loop"] == r["first_gain"] + 1:
            totals["immediate_loop"] += 1
    return dict(
        receipt=packet.digest(ordinary.BOOK),
        totals=totals,
        max_error=max(r.get("error", 0) for r in cases.values()),
        first=next((k for k, v in cases.items() if v.get("remote")), None),
        cases=cases,
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=1, allow_nan=False))
