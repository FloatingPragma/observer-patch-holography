"""Measure the late fifth grant and replay the repeated unforced segment."""

from collections import defaultdict, deque
from fractions import Fraction
from itertools import permutations, product
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
E = run_path(str(HERE / "eighth.py"))
P, IDS = E["P"], E["IDS"]
R = P["R"]
SHA = "c9c4dfa2891dce4ccaad1fd265e90c98d8ede7f845eea90ae937a75c0f734ba9"
HALF = R["C"]["V"]["half"]


def repeat():
    # Start after sixteen committed halves, before the first grant at 38.
    R["C"]["passive"]()
    state = R["C"]["initial"]()
    for h in range(16):
        state, _, _ = HALF(state, 40 + h, False)
    out, got = {}, {}
    for h in range(8):
        state, a, b = HALF(state, 40 + h, False)
        out[h] = a[IDS.index(38)], a[IDS.index(21)]
        got[h] = b[IDS.index(38)], b[IDS.index(21)]
    # Inserting a complete block moves a single payment 21 to 38
    # into the regular part of the sender's and receiver's books.
    assert [v for _, v in out.values() if v] == [[1], [2, 0]]
    assert [v for v, _ in got.values() if v] == [[23], [21], [23]]


def replay(row):
    order, flip, turn, n, grants, (fees, pages), raw, x, y = row
    slots = R["P"]["slots"](True)
    slots[23] = order
    if flip:
        slots[21] = (8, 38)
    if turn:
        slots[38] = (21, 23)
    k = 6 * n
    t = 3 * n
    early = grants[1][0] == 22 + k
    assert grants == [[9 + k, 5 + t, 4], [22 + k + int(not early), 10 + t, 1]]
    assert len(fees) == 6 and sum(fees) == 5 - early
    P["price"]((22 + k, fees, pages), 22 + k, 5 - early, slots, 2)
    b = {u: bytearray() for u in IDS}
    p = {}
    recv = defaultdict(list)
    seen = {u: [0, 0, 0] for u in IDS}
    reporters = (38, 21, 23)
    logs = {u: [] for u in reporters}
    state = R["C"]["initial"]()
    edits = iter(grants)
    request = next(edits)
    for h in range(2 * (22 + 4 * n)):
        state, send, due = HALF(state, 40 + h, False)
        issued = {}
        for u, doors in zip(IDS, send, strict=True):
            for d in doors:
                b[u].append(d)
                v = R["NEAR"][u][d]
                issued[u, v] = u, len(b[u])
        for v, senders in zip(IDS, due, strict=True):
            for u in sorted(senders, key=slots[v].index):
                b[v].append(3 + slots[v].index(u))
                e = v, len(b[v])
                p[e] = issued[u, v]
                recv[v].append(e)
                seen[v] = list(map(max, seen[u], seen[v]))
                if v in logs:
                    seen[v][reporters.index(v)] = len(recv[v])
                    logs[v].append(tuple(seen[v]))
        if request and len(b[38]) >= request[0]:
            assert (len(b[38]), len(recv[38])) == tuple(request[:2])
            stock = list(state[0])
            stock[IDS.index(38)] += request[2]
            state = tuple(stock), state[1]
            request = next(edits, None)
    assert request is None
    assert raw == [b[u].hex() for u in IDS]
    for i, (a, c) in enumerate((x, y), 1):
        assert a == [z[i] for z in logs[38]]
        assert c == [z[0] for z in logs[reporters[i]]]
    return b, p, recv, logs


def predict(row, arm):
    b, p, r, logs = arm
    _, flip, turn, n, _, (fees, _), _, x, y = row
    k, t = 6 * n, 3 * n
    early = sum(fees) == 4
    credit = sum(d >= 3 for d in b[23][: 45 + 2 * k])
    assert credit == 23 + k + early
    assert y[1][credit - 1] == 9 + t + early
    assert p[38, 22 + k] == (23, 42 + 2 * k)
    assert b[38][22 + k] == 2 and R["NEAR"][38][2] == 42
    assert p[21, 17 + k + flip] == (38, 21 + k)
    assert p[r[38][10 + t + int(early and not turn)]] == (21, 22 + k)
    assert x[0][10 + t : 12 + t] == [11 + t - int(early and not turn), 11 + t]
    if early:
        assert b[38][23 + k] == 0
        assert any(p.get((23, j + 2 * k)) == (38, 24 + k) for j in (43, 44, 45))
        assert p[r[38][10 + t + int(turn)]] == (23, 48 + 2 * k)
    assert sum(d >= 3 for d in b[21][: 22 + k]) == 11 + t
    if not turn:
        assert all(p[r[38][2 + 3 * j]] == (21, 4 + 6 * j) for j in range(n + 3))
        assert all(x[0][2 + 3 * j] == 2 + 3 * j for j in range(n + 3))
    # Check the direct contact on both sides as well as the target.
    groups = {}
    block = 0
    for j, d in enumerate(b[38], 1):
        if d >= 3 and (j == 1 or b[38][j - 2] < 3):
            block += 1
        groups[38, j] = block
    for j, tick, group, mark in (
        (16, 9 - turn, 6, 8),
        (22, 11 + int(early and not turn), 8, 11),
        (28, 15 - turn, 11 - early, 14),
    ):
        arrival = r[38][tick + t - 1]
        assert p[arrival] == (21, j + k)
        assert x[0][tick + t - 1] == mark + t
        assert groups[arrival] == group + t
    assert sum(d >= 3 for d in b[38][: 21 + k]) == 9 + t
    # The two competing receipts are in a single intake when the grant
    # buys the additional outgoing job. Otherwise an issue intervenes.
    assert b[38][22 + k : 26 + k] == (
        bytes([2, 0, 3, 4]) if early else bytes([2, 3 if turn else 4, 0, 1])
    )
    past = E["past"](arm, (21, 22 + k))
    assert len(past[IDS.index(38)]) == 21 + k
    return past, logs[21][: 11 + t]


def pairs():
    expected = set(
        product(
            permutations((10, 38, 40)), (False, True), (False, True), (0, 2, 17, 100)
        )
    )
    data = P["read"](HERE / "fifth.json.gz", SHA)
    assert len(data) == 2 * len(expected)
    for x, y in zip(data[::2], data[1::2], strict=True):
        order, flip, turn, n = x[:4]
        expected.remove((tuple(order), flip, turn, n))
        assert x[:4] == y[:4] and x[4][1][0] < y[4][1][0]
        a, b = replay(x), replay(y)
        assert predict(x, a) == predict(y, b)
        yield (a, b), n, turn
    assert not expected


def extend(pair, n, mode, turn):
    """Joint dates on the complete books. Align only the stated prefixes."""
    s = 6 + 3 * n
    U = 2 * s + 5
    end = 22 + 6 * n
    edges = defaultdict(list)
    inc = defaultdict(int)
    fixed = {}

    def lock(z, x):
        assert fixed.setdefault(z, x) == x

    shared = set()
    keys = []
    for arm, (b, p, recv, _) in enumerate(pair):
        sign = 1 - 2 * arm
        idx = {}
        for u, word in b.items():
            for j in range(1, len(word) + 1):
                equal = (u == 21 and j <= end) if mode == "bound" else (u, j) in shared
                node = (u, j, 0 if equal else arm)
                idx[u, j] = node
                if j > 1:
                    edges[idx[u, j - 1]].append(node)
                    inc[node] += 1
                inc[node] += 0
        for d, a in p.items():
            edges[idx[a]].append(idx[d])
            inc[idx[d]] += 1
        if mode == "bound":
            # In common sender coordinates, clear denominators 2(U+1)(U-1).
            origin = 1 + int(arm == 0) * s
            for j, e in enumerate(recv[38], 1):
                lock(idx[e], 2 * ((j - 3) * U + origin) * (U - sign))
            for j in range(n + 3):
                lock(idx[21, 4 + 6 * j], 6 * j * (U * U - 1))
            lock(idx[21, end], U * (U * U - 1))
        else:
            for j, e in enumerate(recv[38], 1):
                value = 4 * j
                if (
                    mode == "tick"
                    and not arm
                    and not turn
                    and j in (11 + 3 * n, 12 + 3 * n)
                ):
                    value -= 2 * (j - 10 - 3 * n)
                lock(idx[e], value)
            for j, e in enumerate(recv[38], 1):
                u, k = p[e]
                if u == 21:
                    shift = 3 if mode == "half" and k != end else 1
                    lock(
                        idx[21, k],
                        4 * (j - int(k == end and not arm and not turn)) - shift,
                    )
        keys.append(idx)
        if not arm and mode != "bound":
            # A local grant is known before 38 writes its next entry.
            # At all other homes keep even bare matching prefixes together.
            for u, word in b.items():
                for j, (x, y) in enumerate(zip(word, pair[1][0][u]), 1):
                    if u == 38 and j > 22 + 6 * n or x != y:
                        break
                    shared.add((u, j))
    q = deque(z for z, v in inc.items() if v == 0)
    # More room between consecutive locked values than entries on any path.
    scale = len(inc) + 1
    floor = (min(fixed.values()) - 1) * scale
    date = defaultdict(lambda: floor)
    while q:
        z = q.popleft()
        if z in fixed:
            assert date[z] <= fixed[z] * scale
            date[z] = fixed[z] * scale
        for y in edges[z]:
            date[y] = max(date[y], date[z] + 1)
            inc[y] -= 1
            if not inc[y]:
                q.append(y)
    assert not any(inc.values())
    assert all(date[u] < date[v] for u, vs in edges.items() for v in vs)
    assert all(date[u] == x * scale for u, x in fixed.items())
    fractions = []
    for arm, ((_, payer, recv, _), idx) in enumerate(zip(pair, keys, strict=True)):
        w = [date[idx[e]] for e in recv[38]]
        deliveries = {
            payer[e][1]: date[idx[e]] - date[idx[payer[e]]]
            for e in recv[38]
            if payer[e][0] == 21
        }
        gaps = [b - a for a, b in zip(w, w[1:])]
        if not turn:
            # Three contacts. The last fraction of the full elapsed span
            # must agree at both ends to within the total delay range.
            a, b, c = [date[idx[21, j]] for j in (4, end - 6, end)]
            x, y, z = w[2], w[s + 2], w[s + 4 + int(not arm)]
            portion = Fraction(c - b, c - a)
            fractions.append(portion)
            d = (x - a, y - b, z - c)
            discrepancy = abs((z - y) - portion * (z - x))
            assert discrepancy == abs(portion * d[0] - d[1] + (1 - portion) * d[2])
            assert discrepancy <= max(d) - min(d)
            if mode == "bound":
                assert portion == Fraction(5, U)
                assert discrepancy == max(d) - min(d) == Fraction(s * gaps[0], U)
        if mode == "bound":
            assert len(set(gaps)) == 1
            delays = [v for j, v in deliveries.items() if j <= end]
            assert (max(delays) - min(delays)) * U == s * gaps[0]
        else:
            split = mode == "tick" and not arm and not turn
            assert all(
                gap
                == scale
                * (
                    2
                    if split and j in (11 + 3 * n, 12 + 3 * n)
                    else 8
                    if split and j == 13 + 3 * n
                    else 4
                )
                for j, gap in enumerate(gaps, 2)
            )
            for j, value in deliveries.items():
                lag = 3 if mode == "half" and j != end else 1
                if mode in ("half", "wait") and j == end and not arm and not turn:
                    lag = 5
                assert value == scale * lag
            if mode == "half":
                assert max(d) - min(d) == 2 * scale

    assert turn or fractions[0] == fractions[1]


def check():
    repeat()
    for pair, n, turn in pairs():
        if not turn:
            extend(pair, n, "bound", turn)
            extend(pair, n, "half", turn)
        extend(pair, n, "wait", turn)
        extend(pair, n, "tick", turn)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
    print(
        "96 paired releases. Exact timing bounds and both complete controls verified."
    )
