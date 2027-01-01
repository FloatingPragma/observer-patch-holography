"""Reconstruct both passive registers and every posted payment through settlement."""

from collections import Counter, defaultdict
from itertools import groupby


def replay(lab, chart, key, *, sweep=False):
    p, h, d, s, x, f, y = sites = lab["sites"]
    name, burst = key.split("-")
    if sweep:
        assert name == "A30" and int(burst) in range(0, 31, 3)
    else:
        assert burst in ("24", "25", "26", "27")
    assert name in ("U30", "W43", "B30", "B43") or (
        len(name) == 3 and name[0] == "A" and name[1] in "34" and name[2] in "0123"
    )
    n, k = map(int, name[1:])
    size = int(burst)
    targets = [chart[p][0][i % 3] for i in range(size)]
    assert chart[p][0][0] == f
    run = lab["runs"][key]
    stock = Counter({u: 321 if u in (p, h, d) else 1 for u in sites})
    hands, counts, spent = Counter(), Counter(), Counter()
    words = defaultdict(bytearray)
    known = {x: Counter(), h: Counter()}
    marks = {x: [], h: []}
    clock = Counter()
    # Post hoc identity audit. Store each strict increase in the X record
    # along the return route, indexed by the observer's own receipt number.
    seen = {v: {} for v in (s, p, h)}

    def issue(u):
        assert stock[u] > 1
        slot = hands[u]
        hands[u] = (slot + 1) % 3
        spent[u] += 1
        words[u].append(slot)
        stock[u] -= 1
        return chart[u][0][slot]

    def receive(v, slot):
        u = chart[v][1][slot]
        stock[v] += 1
        counts[v] += 1
        words[v].append(3 + slot)
        if v in seen and known[x][u] > known[x][v]:
            seen[v][known[x][u]] = (u, counts[v])
        for reader, latest in known.items():
            latest[v] = counts[v] if reader == v else max(latest[v], latest[u])
            if v != reader and v in marks:
                marks[v].append(latest[v])
        if (u, v) == (h, p) or (u == p and v in (h, s, f)):
            clock[v] += 1

    funded = Counter()
    lane = idle = extra = 0
    while idle < 2:
        before = clock[p]
        pending = defaultdict(list)
        paid = False
        for u in list(stock):
            if u < 0 or u % 2 != lane:
                continue
            for _ in range(min(3, stock[u] - 1)):
                paid = True
                v = issue(u)
                if v < 0:
                    stock[v] += 1
                else:
                    assert v % 2 != lane
                    pending[v].append(chart[v][1].index(u))
        for v, slots in pending.items():
            assert len(slots) == len(set(slots))
            for slot in sorted(slots):
                receive(v, slot)

        # This counter never advances during a mounted issue.
        t = clock[p]
        if before < t <= 104:
            assert t == before + 1 and spent[p] == 3 * t + extra
            assert spent[h] == spent[d] == 3 * t
            for v in (h, s, f):
                assert clock[v] == t + targets[:extra].count(v)
            if t == 22:
                stock[s] += k
                stock[x] += n - k
            fast = None
            if name.startswith("B"):
                if t == 23:
                    for u, amount in (
                        (f, 3 if name == "B30" else 2),
                        (y, 1 if name == "B30" else 2),
                    ):
                        funded[u] += amount
                        stock[u] += amount
            elif name.startswith("A"):
                if t in (23, 37):
                    fast = f
            elif t == 22:
                fast = y
            elif name == "W43" and t == 23:
                fast = f
            elif 30 <= t <= 97 and (t - 30) % 8 < 4:
                fast = y if (t - 30) % 8 < 2 else f
            if fast is not None:
                stock[fast] += 1
                funded[fast] += 1

            if t == 48:
                assert not extra and hands[p] == 0
                initial = stock[p]
                for target in targets:
                    v = issue(p)
                    assert v == target
                    receive(v, chart[v][1].index(p))
                assert hands[p] == size % 3 and stock[p] == initial - size
                assert clock[p] == t
                for v in (h, s, f):
                    assert clock[v] == t + targets.count(v)
                extra = size
        idle = 0 if paid else idle + 1
        lane = 1 - lane

    assert extra == size and clock[p] >= 104
    assert (funded[f], funded[y]) == {
        "B": (3, 1) if name == "B30" else (2, 2),
        "A": (2, 0),
        "U": (18, 19),
        "W": (19, 19),
    }[name[0]]
    assert run["marks"] == [marks[x], marks[h]]
    assert run["words"] == {str(u): w.hex() for u, w in words.items()}
    assert run["loss"] == stock[-1] and all(v == 1 for u, v in stock.items() if u >= 0)

    # Locate the P intake and H count of each X mark without the service order.
    def ordinal(v, origin):
        tag = 3 + chart[v][1].index(origin)
        total = 0
        out = [0]
        for op in words[v]:
            if op >= 3:
                total += op == tag
                out.append(total)
        return out

    local = ordinal(h, p)
    # H may follow S inside P's intake, so number complete incoming groups.
    intake = [0]
    for incoming, group in groupby(words[p], lambda code: code >= 3):
        if incoming:
            t = intake[-1] + 1
            intake.extend(t for _ in group)

    replies = {}
    for m, (sender, j) in seen[h].items():
        q = local[j]
        if not 73 <= q <= 89:
            continue
        assert sender == p and seen[p][m][0] == s and seen[s][m][0] == x
        assert marks[h][j - 1] == m and q - local[marks[x][m - 1]] == 3
        t = intake[seen[p][m][1]]
        assert q == t + 1 + targets.count(h)
        assert q not in replies
        replies[q] = (t, m)
    return counts.total(), replies
