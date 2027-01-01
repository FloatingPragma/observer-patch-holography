"""Infer contact ranges from purchases and compare first altered local intakes."""

from collections import Counter
from fractions import Fraction as F
from gzip import decompress
from itertools import groupby
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE.parents[1] / "read.py"))
M = 65537
BANDS = ((1, 1), (F(5, 2), 3), (F(21, 4), 8), (F(85, 8), 21))
LAG = {"01010": 3, "01001": 10, "00101": 4, "00100": 12}


def receive(file):
    return json.loads(decompress((HERE / file).read_bytes()))


def purchase(a, b, c, d, budget):
    """Two issue counts per copy. No site, handshake, clock, or restoration flag."""
    u, v, w, y = [F(i, 3 * budget) for i in (a, b, c, d)]
    e = F(28, budget)
    lo, hi = max(v, w) - e, min(v, w) + e
    assert 0 < lo <= hi and min(u, y) > e
    low = (u - e) * (y - e) / hi - hi
    high = (u + e) * (y + e) / lo - lo
    # Outward-closed bands for conservative separation.
    assert high <= F(341, 16)
    lengths = [
        j for j, (left, right) in enumerate(BANDS, 1) if left <= high and right >= low
    ]
    assert len(lengths) == 1
    return lengths[0], low, high


def estimates(row):
    t = row["sites"].index(row["terminal"])
    readings = []
    for case in ("buyP", "buyT"):
        for index in (1, t):
            w = bytes.fromhex(row["books"][case][index])
            readings.append(sum(k < 3 for k in w))
    return purchase(*readings, M)


def closed(word, slot):
    """P groups receipts by its own intervening payments."""
    groups = []
    for is_credit, vs in groupby(word, lambda v: v >= 3):
        if is_credit:
            group = list(vs)
            groups.append((group.count(slot), len(group) - group.count(slot)))
    return groups


def difference(row):
    """Only P's book, paying neighbour S and first dispatch are disclosed."""
    slot = 3 + row["incoming"][1].index(row["sites"][0])
    traces = []
    for key in ("send", "exit"):
        p = bytes.fromhex(row["books"][key][1])
        assert p[0] == slot and p[1] < 3 and p[2] >= 3
        traces.append(closed(p, slot))
    for age, (u, v) in enumerate(zip(*traces)):
        assert u[0] == v[0] == 1 and u[1] <= 1 and v[1] <= 1
        if u != v:
            assert u[1] == 1 and v[1] == 0
            return age
    raise AssertionError("No observed change before the pilot stopped")


def probe(row):
    """Report whether P hears the line in the same grant as a payment into it."""
    s = row["sites"][0]
    port = next(i for i, k in enumerate(row["doors"][1]) if k not in (s, row["sink"]))
    back = 3 + row["incoming"][1].index(row["doors"][1][port])
    bits = ""
    for grant in row["grants"]:
        w = bytes.fromhex(grant[1])
        if port in w:
            assert w.count(port) == 1 and w.count(back) <= 1
            bits += str(w.count(back))
        else:
            assert back not in w
    assert len(bits) == 5
    return bits


def chart(row):
    ids = row["sites"]
    n = len(ids)
    assert n == len(set(ids)) <= 6452
    assert ids[1] == 8 and ids[0] == {2: 49, 202: 19}[row["level"]]
    assert row["sink"] not in ids
    d = [[(ids + [row["sink"]]).index(w) for w in line] for line in row["doors"]]
    slots = []
    for i, doors in enumerate(d):
        assert len(doors) == 3
        peers = [j for j in doors if j < n]
        assert len(peers) == len(set(peers))
        assert all(i in d[j] and (ids[i] - ids[j]) % 2 for j in peers)
        priority = sorted([ids[j] for j in peers], reverse=row["priority"])
        assert row["incoming"][i] == priority + [-1] * (3 - len(priority))
        slots.append({ids.index(v): 3 + j for j, v in enumerate(priority)})
    # Confirm tree and reconstruct the path after the timing comparison.
    assert sum(map(len, slots)) == 2 * n - 2 and set(slots[0]) == {1}
    seen = {1: None}
    todo = [1]
    for i in todo:
        for j in slots[i]:
            if j not in seen:
                seen[j] = i
                todo.append(j)
    assert len(seen) == n
    t = ids.index(row["terminal"])
    path = [t]
    while path[-1] != 1:
        path.append(seen[path[-1]])
    return (d, slots), path[::-1]


def certify(row, distance):
    graph, path = chart(row)
    d, slots = graph
    assert len(path) == distance + 1
    assert row["hands"]["buyP"] == row["hands"]["buyT"]
    assert set(slots[1]) == {0, path[1]}
    assert len(slots[path[-1]]) == 1
    assert [
        i
        for i, (u, v) in enumerate(
            zip(row["hands"]["send"], row["hands"]["exit"], strict=True)
        )
        if u != v
    ] == [path[-1]]
    for case, (payer, budget) in {
        "buyP": (1, M),
        "buyT": (path[-1], M),
        "send": (0, 300),
        "exit": (0, 300),
    }.items():
        hand = row["hands"][case]
        if payer == 0:
            assert all(d[i][hand[i]] == j for i, j in zip(path, path[1:]))
            assert d[path[-1]][hand[path[-1]]] == (
                path[-2] if case == "send" else len(d)
            )
        words = list(map(bytes.fromhex, row["books"][case]))
        R["settle"](
            row,
            graph,
            [budget * int(i == payer) for i in range(len(d))],
            hand,
            0,
            words,
        )
        if distance == 4 and payer == 0:
            groups = [
                set(group)
                for credit, group in groupby(words[path[1]], lambda k: k >= 3)
                if credit
            ]
            both = {slots[path[1]][j] for j in (1, path[2])}
            assert groups[1] == (both if case == "send" else {slots[path[1]][1]})
    if "grants" in row:
        h = row["hands"]["exit"]
        lane = 0
        for grant in row["grants"]:
            h, lane, *_ = R["settle"](
                row,
                graph,
                [0, 1] + [0] * (len(d) - 2),
                h,
                lane,
                list(map(bytes.fromhex, grant)),
            )
        assert distance == 3 and len(d) == 5
        turns = tuple(
            d[i][(row["hands"]["exit"][i] + 1) % 3] == prev
            for prev, i in zip(path, path[1:-1])
        )
        return {
            (True, True): 3,
            (True, False): 10,
            (False, True): 4,
            (False, False): 12,
        }[turns]


def check():
    initial = receive("books.json.gz")
    pulses = receive("pulses.json.gz")
    assert (len(initial), len(pulses)) == (20, 32)
    old = {}
    matched = Counter()
    covered = Counter()
    bands = {}
    for row in initial + pulses:
        distance, lo, hi = estimates(row)
        sequence = "grants" in row
        if sequence:
            bits = probe(row)
            prediction = LAG[bits]
        lag = difference(row)
        # Now disclose the hidden books.
        kind = certify(row, distance)
        tag = row["level"], row["priority"], tuple(row["sites"])
        if sequence:
            assert kind == prediction == lag
            if tag in old:
                assert old[tag] == {k: v for k, v in row.items() if k != "grants"}
            covered["prompt", bits, tag in old] += 1
            matched[tag[:2], bits] += 1
            if lag in (10, 12):
                # Check the extra turns directly in P's own book.
                slot = 3 + row["incoming"][1].index(row["sites"][0])
                port = row["doors"][1].index(row["sites"][2])
                for case in ("send", "exit"):
                    p = bytes.fromhex(row["books"][case][1])
                    dates = [
                        p[:i].count(slot) - 1 for i, k in enumerate(p) if k == port
                    ]
                    assert dates[:4] == [0, 3, 5 if lag == 10 else 6, 8]
                    if lag == 12:
                        assert dates[4] == 11
        else:
            assert tag not in old
            old[tag] = row
            if distance == 3:
                assert row["terminal"] == {2: 165, 202: 23}[row["level"]]
            covered["original", distance, lag] += 1
        assert lag >= distance
        if distance not in bands:
            bands[distance] = lo, hi
        else:
            a, b = bands[distance]
            bands[distance] = min(lo, a), max(hi, b)
    assert len({(r["level"], r["priority"], tuple(r["sites"])) for r in pulses}) == 32
    assert matched == {
        ((n, p), s): 2 for n in (2, 202) for p in (False, True) for s in LAG
    }
    assert covered == {
        **{("original", k, k): 4 for k in range(1, 5)},
        ("original", 3, 12): 4,
        **{("prompt", s, False): (4 if LAG[s] in (3, 12) else 8) for s in LAG},
        ("prompt", "01010", True): 4,
        ("prompt", "00100", True): 4,
    }
    print(
        "20 original comparisons. 32 predictions from prompts, including 24 new ones."
    )
    assert {
        k: (int(1000 * a), -int((-1000 * b) // 1)) for k, (a, b) in bands.items()
    } == {1: (993, 1007), 2: (2969, 3031), 3: (7821, 8186), 4: (17180, 18898)}
    for k, (a, b) in sorted(bands.items()):
        print(
            "Contacts",
            k,
            "outer bounds in thousandths",
            int(1000 * a),
            -int((-1000 * b) // 1),
        )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
