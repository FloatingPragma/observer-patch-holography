"""Calibrate from one purchase, omitting the later record at 46."""

from collections import Counter
from itertools import combinations, product
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
L = run_path(str(HERE / "read.py"))
T, R = L["T"], L["R"]


def past(w):
    b = w[46]
    i = L["groups"]({46: b})[2][31, 46, 25][1]
    while i < len(b) and b[i][0]:
        i += 1
    k = i
    while i < len(b) and i < k + 3 and not b[i][0]:
        i += 1
    assert i > k
    return {**w, 46: b[:i]}


def compare(w, stats, normal, reverse):
    visible = past(w)
    received = L["groups"]({46: visible[46]})[2]
    predicted = L["reader"](visible, None)[0]
    for a, b in combinations(L["PEERS"], 2):
        for x, y in product(range(26, 36), repeat=2):
            u, v = (a, 46, x), (b, 46, y)
            if u in received or v in received:
                stats["visible"] += 1
                continue
            if (a, x) not in predicted or (b, y) not in predicted:
                stats["missing"] += 1
                continue
            p = L["contrast"](predicted[a, x], predicted[b, y])
            if isinstance(p, str):
                stats[p] += 1
                continue
            stats["certified"] += 1
            stats["control"] += (x < y) == (p > 0) and (x == y) == (p == 0)
            stats["tie"] += p == 0
            assert normal[v][0] - normal[u][0] == 2 * p
            assert reverse[v][0] - reverse[u][0] == 2 * p
            if p == 0:
                assert (normal[u][1] < normal[v][1]) != (reverse[u][1] < reverse[v][1])
            else:
                assert (
                    (normal[u][1] < normal[v][1])
                    == (reverse[u][1] < reverse[v][1])
                    == (p > 0)
                )


def phase(w, leading=False):
    others = {u: b for u, b in w.items() if u != 46}
    row = L["reader"](others | L["prefix"](w), None, leading)
    return L["wait"](others, row)


def last_two(visible):
    """Complete the last two intakes from the neighbours, without the hidden tail."""
    b = visible[46]
    paid = L["groups"]({46: b})[0]
    assert b[-1] == (0, 31)
    outgoing = Counter()
    incoming = Counter()
    for u in L["PEERS"]:
        for inc, v in visible[u]:
            if v == 46:
                if inc:
                    outgoing[u] += 1
                else:
                    incoming[u] += 1
    for inc, v in b:
        if inc:
            incoming[v] -= 1
        else:
            outgoing[v] -= 1
    # The contacts exhaust the three doors. A cleared book ends with zero surplus.
    assert +incoming == Counter({31: 1, 27: 1}) and +outgoing == Counter({27: 1, 71: 1})
    assert all(t >= 0 for t in [*incoming.values(), *outgoing.values()])
    assert sum(outgoing.values()) == sum(incoming.values()) == 2
    # Payment 37 went to 31. The registered cyclic successors are 27 then 71.
    assert paid[46, 31, 37] == len(b) - 1
    assert [v for a, v in b if not a][-3:] == [27, 71, 31]
    valid = []
    tests = []
    for order in ((27, 31), (31, 27)):
        for together in (False, True):
            i, j = order
            tail = (
                ((1, i), (1, j), (0, 27), (0, 71))
                if together
                else ((1, i), (0, 27), (1, j), (0, 71))
            )
            candidate = visible | {46: b + tail}
            _, s, g = L["groups"](candidate, True)
            _, _, rows = L["forest"](s, g)
            # Every admissible first service advances one link. On a closed
            # comparison the signed sum of link counts must therefore be zero.
            defect = max(abs(sum(x.values())) for x in rows)
            tests.append(defect)
            if not defect:
                valid.append(candidate)
    assert tests == [0, 2, 4, 2]
    (unique,) = valid
    answer = L["wait"](visible, L["reader"](unique, None, True))
    return unique[46], answer


def check():
    data = T["read"](HERE.parent / "orders.json.gz")
    src = T["read"](HERE.parents[5] / "source.json.gz")
    panels = T["read"](HERE / "books.json.gz")
    scores = Counter()
    waits = Counter()
    extended = Counter()
    for a in L["ARMS"]:
        d = R["calibrate"](src[a], data[a]["high"])
        earlier = R["unpack"](d, data[a]["4-11"])
        assert phase(earlier) == ("unproved", 37)
        assert phase(earlier, True) == (17 if a == L["ARMS"][0] else 12, 37)
        for label, record in panels["normal"][a].items():
            w = R["unpack"](d, record)
            result = phase(w)
            second = phase(w, True)
            decoded = None
            if isinstance(second, tuple) and isinstance(second[0], str):
                visible = {u: b for u, b in w.items() if u != 46} | L["prefix"](w)
                decoded, second = last_two(visible)
                assert decoded == w[46] and second == (24, 38)
                assert a == L["ARMS"][0] and label == "9-4"
            g = {int(v): 7 for v in src[a]["collar"]["grants"]}
            g[71], g[29] = 6, 8
            g[31], g[50] = map(int, label.split("-"))
            normal, issues = L["replay"](d, g, record)
            rev, _ = L["replay"](d, g, panels["reverse"][a][label], True)
            compare(w, scores, normal, rev)
            if isinstance(result, str):
                waits[result] += 1
            else:
                n, j = result
                waits[n] += 1
                if isinstance(n, int):
                    assert issues[31, 46, j] - normal[46, 31, 37][0] - 1 == 2 * n
            if isinstance(second, str):
                extended[second] += 1
            else:
                n, j = second
                extended[n] += 1
                if isinstance(n, int):
                    assert issues[31, 46, j] - normal[46, 31, 37][0] - 1 == 2 * n
    assert scores == {
        "certified": 3910,
        "missing": 3372,
        "control": 2278,
        "uncalibrated": 1559,
        "separate": 557,
        "unproved": 122,
        "tie": 101,
        "visible": 80,
    }
    assert waits == {
        0: 9,
        "absent": 8,
        "unproved": 3,
        "no reply": 3,
        4: 2,
        3: 2,
        2: 2,
        9: 1,
        7: 1,
        20: 1,
    }
    assert extended == {
        0: 9,
        "absent": 8,
        "no reply": 3,
        4: 2,
        3: 2,
        2: 2,
        9: 1,
        7: 1,
        20: 1,
        10: 1,
        8: 1,
        24: 1,
    }
    print(scores, waits, extended)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
