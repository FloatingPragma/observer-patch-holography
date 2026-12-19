"""Cross-check release and omitted dwell by walking a single hand on the second delivery."""

import numpy as np

from ...chime import ports, sphere
from ...unison_loom import connection
from ...unison_weave.law import PLUS, setup
from ..audit import _tick


def _markers(row, history, controlled):
    """Recover the exposures actually encountered, independently of the forecast."""
    a, b = row["j"], row["b"]
    dwell = list(row["dwell"])
    if (
        not dwell
        or dwell != list(range(min(dwell), max(dwell) + 1))
        or dwell[0] <= 1
        or dwell[-1] >= row["t"]
    ):
        raise ValueError("invalid remote hold")
    reply = []
    for t in dwell:
        called = history[t]
        if len(called) != 3 or any(i != b or moved for i, j, e, moved in called):
            raise ValueError("hand left B before the end of the hold")
        reply.extend((t, e) for i, j, e, moved in called if j != a)
    if controlled:
        if len(history[2]) != 3 or any(
            i != a or moved for i, j, e, moved in history[2]
        ):
            raise ValueError("launch at wrong station")
        launch = [(2, e) for i, j, e, moved in history[2]]
        if len(reply) != 3 * len(dwell):
            raise ValueError("shared controlled marker")
    else:
        departures = [
            (t, e)
            for t, calls in history.items()
            if t < dwell[0]
            for i, j, e, moved in calls
            if i == a and moved
        ]
        if not departures:
            raise ValueError("no departure from A")
        launch = departures[-1:] if departures[-1][0] > 1 else []
    for name, expected in (("launch", launch), ("reply", reply)):
        if sorted(map(tuple, row[name])) != sorted(expected):
            raise ValueError("unexpected " + name + " markers")


def predictions(info, tape, rows):
    """Return (nominal, skipped free turns at B) in request order, using no answers."""
    if "seed" in info:
        raise ValueError("expected an observer delivery")
    rows = list(rows)
    if not rows:
        return []
    m = max(row["t"] for row in rows)
    if not 1 <= m <= min(info["passes"], len(tape["lab"])):
        raise ValueError("release outside observation window")
    mesh = connection.Mesh(info)
    lo, hi = mesh.ends.T
    n = len(info["faces"])
    edge = {(int(i), int(j)): e for e, (i, j) in enumerate(mesh.ends)}
    axes = setup(info)[-1]
    h = ports.H[axes]
    square = h @ h
    word = sphere._codes(info).reshape(n, info["passes"], 3)[:, :m].astype(int)
    hands = [np.column_stack([PLUS, PLUS]) for row in rows]
    places = [row["origin"] for row in rows]
    calls = [{} for row in rows]
    answer = [None] * len(rows)
    tick = _tick()
    for t in range(1, m + 1):
        lab = tape["lab"][t - 1]
        codes = word[:, t - 1, :]
        change = codes // 3 % 3 - codes // 27
        lower = (lab[lo] == hi[:, None]).argmax(axis=1)
        upper = (lab[hi] == lo[:, None]).argmax(axis=1)
        gain = change[lo, lower]
        if not np.array_equal(gain, -change[hi, upper]):
            raise ValueError("inconsistent signed transfer")
        theta = (np.sqrt(connection.S) * (tape["lo"][t - 1] - tape["hi"][t - 1]) / 2)[
            :, None, None
        ]
        if t == 1:
            a = np.expm1(1j * theta)
            link = np.eye(5) + a * ports.P[axes] + a.conj() * ports.Q[axes]
            electric = np.zeros_like(link)
        rotation = np.eye(5) + 1j * np.sin(theta) * h + (np.cos(theta) - 1) * square
        for k, row in enumerate(rows):
            if answer[k] is not None:
                continue
            q = int(info["initial_loads"][row["origin"]]) - 1
            if abs(q) != 1:
                raise ValueError("expected discrepancy")
            hand = hands[k]
            hand[:, 0] = tick @ hand[:, 0]
            if t not in row["dwell"]:
                hand[:, 1] = tick @ hand[:, 1]
            site = places[k]
            slot = 0
            spent = False
            calls[k][t] = []
            while slot < 3:
                other = int(lab[site, slot])
                e = edge[min(site, other), max(site, other)]
                u, v, x, y = (int(codes[site, slot]) // p % 3 for p in [27, 9, 3, 1])
                back = int(upper[e] if site < other else lower[e])
                if (
                    u != (1 if spent else 1 + q)
                    or codes[other, back] != 27 * v + 9 * u + 3 * y + x
                    or int(lab[other, back]) != site
                ):
                    raise ValueError("mismatched transfer witnesses")
                if not spent and u == v:
                    raise ValueError("ambiguous return")
                if abs(u - v) == 2:
                    if site != row["j"]:
                        raise ValueError("cancelled away from A")
                    spent = True
                hand = (rotation[e] if site < other else rotation[e].conj().T) @ hand
                moves = bool((u + v) % 2 and x != u)
                calls[k][t].append((site, other, e, moves))
                if moves:
                    hand = (link[e] if site < other else link[e].conj().T) @ hand
                    site, slot = other, back
                slot += 1
            hands[k], places[k] = hand, site
            if spent:
                if (
                    t != row["t"]
                    or site != row["j"]
                    or not change[site].any()
                    or codes[site, -1] // 3 % 3 != 1
                ):
                    raise ValueError("wrong detector or release time")
                _markers(row, calls[k], n == 80)
                np.testing.assert_allclose(
                    np.linalg.norm(hand, axis=0), 1, rtol=0, atol=1e-9
                )
                amplitude = hand[0] + (-1j if site % 2 else 1) * hand[3]
                answer[k] = tuple(map(float, np.abs(amplitude) ** 2 / 2))
        if t < m:
            link, electric = mesh.step(link, electric, gain)
    if any(x is None for x in answer):
        raise ValueError("missing release")
    return answer
