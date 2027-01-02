"""Trace both original labels, check the issue controls and test equal flights."""

from collections import Counter
from itertools import product
from pathlib import Path
from runpy import run_path
import json

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE.parent / "rate_transfer.py"))
S = R["S"]
D = S["DOORS"]
PLAN = json.loads((HERE / "PREREG.json").read_bytes())
LEFT = {19, 21, 23, 3}
HEX = (8, 21, 38, 23, 10, 3)


def setup():
    for i, orders in enumerate(
        ((19, 19, 21, 21, 23, 10, 40, 40), (19, 19, 21, 21, 38))
    ):
        hand = dict(zip(D, S["START"][i], strict=True))
        for u in orders:
            S["pay"](hand, u)
        assert list(hand.values()) == PLAN["hands"]
    # Vertices of a unit hexagon and two radial extensions.
    points = dict(
        zip(HEX, [(2, 0), (1, 1), (-1, 1), (-2, 0), (-1, -1), (1, -1)], strict=True)
    )
    points.update({19: (4, 0), 40: (-4, 0)})
    for u, ns in D.items():
        for v in filter(bool, ns):
            x, y = points[u]
            a, b = points[v]
            assert (x - a) ** 2 + 3 * (y - b) ** 2 == 4
            assert (u in LEFT) != (v in LEFT)


def replay(row, relay=True):
    rev, early, marked, arm, prep, history = row
    hands = dict(zip(D, PLAN["hands"], strict=True))
    labels = {u: ((u == 19) + 2 * (u == 40)) * marked for u in D}
    words = {u: bytearray() for u in D}
    excess = Counter()
    rank = {u: i for i, u in enumerate(sorted(D, reverse=rev))}
    last = dict.fromkeys(D, -(10**8))
    route = {19: [19], 40: [40]}
    received = []
    edges = []

    def snapshot():
        return [w.hex() for w in words.values()]

    def step(left, index, measure):
        pending = []
        for u in D:
            if (u in LEFT) != left:
                continue
            for j in range(min(3, excess[u])):
                excess[u] -= 1
                k = hands[u]
                hands[u] = (k + 1) % 3
                v = D[u][k]
                issue = index * 100 + 3 * rank[u] + j
                assert issue > last[u]
                last[u] = issue
                words[u].append(8 * labels[u] + k)
                if v:
                    pending.append((issue + 50, v, u, labels[u]))
        arrivals = []
        for end, v, u, bits in sorted(pending):
            assert end > last[v]
            last[v] = end
            words[v].append(8 * bits + 3 + S["SLOTS"][rev, v].index(u))
            if relay:
                labels[v] |= bits
            excess[v] += 1
            if measure:
                arrivals.append(v)
                edges.append((u, v, bits, end))
                for start, flag in ((19, 1), (40, 2)):
                    chain = route[start]
                    if bits & flag and chain[-1] != 23 and u == chain[-1]:
                        chain.append(v)
                if v == 23:
                    received.append((u, bits, end, index))
        if measure and not early:
            assert len(set(arrivals)) == len(arrivals)

    # Only one unit at a time before launch.
    visit = -100
    for u, raw in zip(PLAN[arm], prep, strict=True):
        excess[u] += 1
        while any(excess.values()):
            (who,) = [v for v in D if excess[v]]
            step(who in LEFT, visit, False)
            visit += 1
        assert snapshot() == raw
    assert visit < 0 and not words[23] and not words[40]
    before = {u: len(words[u]) for u in D}
    offer = [19]
    count = 0
    # The first opportunity after clearance is silent. Then 19 pays.
    active_left = False
    for i, (given, raw) in enumerate(history):
        assert given == offer
        excess.update(given)
        step(active_left, i, True)
        active_left = not active_left
        if relay:
            assert snapshot() == raw
        else:
            assert contacts(snapshot()) == contacts(raw)
        offer = []
        posts = {v: sum(k % 8 < 3 for k in words[v][before[v] :]) for v in (19, 40)}
        if count < 3 and posts[19] and posts[40] == count:
            offer = [40] * (3 if early else 1)
            count += len(offer)
    assert count == 3 and not any(excess.values())
    assert [k % 8 for k in words[40][:3]] == [0, 1, 2]
    assert len(received) == 2 and received[0][3] < received[1][3]
    if not early:
        # Count only working transfers, including the pilot. No imposed flight dates
        # are used to decide the observed receipt order.
        assert all(sum(e[0] == u for e in edges) > 0 for u in (19, 40))
    return received, route, edges


def contacts(row):
    return [bytes(k % 8 for k in bytes.fromhex(w)) for w in row]


def check():
    setup()
    rows = R["read"](
        HERE / "records.json.gz",
        "438519d8e62608b11501405aa19aa9beb845c25a3c4e419a187072eb0f840158",
    )
    assert [tuple(r[:4]) for r in rows] == list(
        product((False, True), (False, True), (False, True), "AB")
    )
    baseline = {}
    local = {}
    for row in rows:
        rev, early, marked, arm, prep, history = row
        key = rev, early, arm
        for u in (19, 40, 23):
            prior = tuple(t[list(D).index(u)] for t in prep)
            assert local.setdefault((rev, marked, u), prior) == prior
        trace = [(g, contacts(t)) for g, t in history]
        assert baseline.setdefault(key, trace) == trace
        hits, path, edges = replay(row)
        target = 38 if arm == "A" else 10
        expected = [target, 40] if arm == "A" and not early else [40, target]
        assert [v for v, *_ in hits] == expected
        if marked:
            assert path[19] == [19, 8, 21, 38] + (
                [] if arm == "A" else [21, 8, 3, 10]
            ) + [23]
            assert path[40] == [40, 23]
            stripped = replay(row, False)[0]
            assert all(bits & 1 == 0 for _, bits, _, _ in stripped)
            if early:
                assert [t[1] for t in hits] == [2, 3]
            else:
                assert [t[1] for t in hits] == ([1, 2] if arm == "A" else [2, 1])
                assert [v for u, v, _, _ in edges if u == 19] == [8]
            print(rev, early, arm, [(v, b, t) for v, b, t, _ in hits])
        else:
            assert not any(x[1] for x in hits)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    check()
