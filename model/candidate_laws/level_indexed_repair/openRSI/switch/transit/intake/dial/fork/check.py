"""Check the trigger, the paired returns and the exact local clock implication."""

from collections import defaultdict
from gzip import compress, decompress
import sys
from fractions import Fraction as F
from itertools import pairwise
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
L = run_path(str(HERE.parent / "launch.py"))
R = L["R"]
S = L["TEST"]["R"]["H"]["P"]["L"]["S"]
graph = L["TEST"]["R"]["H"]["graph"]
add = L["add"]


def diff(x, y):
    return add(x, y, -1)


def rt(u, v):
    return {(u, v): 1, (v, u): 1}


def decode(row, case, priority):
    start = {int(u): v for u, v in row["start"].items()}
    roster = {int(u): v for u, v in row["roster"].items()}
    for name, (doors, order, before) in case["extra"].items():
        u = int(name)
        assert u not in roster
        start[u] = before
        roster[u] = [doors, order]
    if priority:
        roster[27] = [roster[27][0], roster[27][1][::-1]]
    w = {
        int(u): S["answer"](int(u), bytes.fromhex(t), roster)
        for u, t in case["words"].items()
    }
    return w, start, roster


def matches(w, start, sink):
    # A close is the last consecutive receipt. Ignore a cold worker's very
    # first receipt. All later intakes give service before the next intake.
    pred = graph(w, sink)
    closes = {}
    launch = {}
    delivery = {}
    for u, book in w.items():
        n, _, resident, _ = start[u]
        skip = not resident
        last = None
        for i, (inc, _) in enumerate(book):
            if inc:
                n += 1
                if skip:
                    skip = False
                    continue
                j = i
                while j + 1 < len(book) and book[j + 1][0]:
                    j += 1
                last = j
                k = (u, n + j - i)
                delivery[u, i] = k
                closes[k] = (u, j)
            elif last is not None and i <= last + 3:
                launch[u, i] = (u, n)
    edges = []
    for val, end in delivery.items():
        origin = pred[val][-1]
        assert origin[0] != val[0]
        if origin in launch:
            edges.append((launch[origin], end))
    return pred, closes, sorted(edges)


def rounds(edges):
    children = defaultdict(list)
    for a, b in edges:
        children[a].append(b)
    trips = defaultdict(list)
    for a in children:
        if a[0] == 186:
            for b in children[a]:
                for c in children.get(b, ()):
                    if c[0] == 186:
                        trips[a[1], c[1]].append(b[0])
    return {k: sorted(v) for k, v in trips.items() if k[0] >= 15}


def quotient(edges):
    # Subtract the equal-price fit and fix R. A residual edge value can
    # have either sign. It records a possible change, in common units.
    graph = defaultdict(list)
    for a, b in edges:
        graph[a].append((b, (a[0], b[0]), 1))
        graph[b].append((a, (a[0], b[0]), -1))
    pivots = {}

    def reduce(x):
        out = {}
        while x:
            k = max(x)
            c = x.pop(k)
            if k not in pivots:
                out[k] = c
            else:
                for i, v in pivots[k].items():
                    z = x.get(i, 0) + v * c
                    if z:
                        x[i] = z
                    else:
                        x.pop(i, None)
        return out

    def impose(x):
        row = reduce(x)
        if not row:
            return False
        k = max(row)
        value = -row.pop(k)
        pivots[k] = {
            i: j // value if j % value == 0 else F(j, value) for i, j in row.items()
        }
        return True

    impose(R.copy())
    height = {}
    origin = {}
    expr = {}
    for initial in graph:
        if initial in expr:
            continue
        height[initial] = 0
        expr[initial] = {}
        origin[initial] = initial
        queue = [initial]
        for a in queue:
            for b, d, sign in graph[a]:
                z = add(expr[a], {d: sign})
                if b in expr:
                    assert height[b] == height[a] + sign
                    impose(diff(z, expr[b]))
                else:
                    height[b] = height[a] + sign
                    origin[b] = initial
                    expr[b] = reduce(z)
                    queue.append(b)

    def signature(x):
        return origin[x], reduce(expr[x].copy())

    def interval(u, i, j):
        a, b = (u, i), (u, j)
        if signature(a) != signature(b):
            return None
        length = height[b] - height[a]
        assert length > 0 and length % 2 == 0
        return length // 2

    return interval, lambda form: not reduce(form.copy()), len(pivots), impose


def audit(case, roster, stock, hands, sink, lane, initial, react, credit):
    # Confirm the archive. Service order here is used only to replay signed words.
    stock = stock.copy()
    hands = hands.copy()
    credit = credit.copy()
    logs = {u: bytearray() for u in stock}
    grants = defaultdict(list)

    def fund(u, n):
        assert n > 0 and u != sink
        stock[u] += n
        grants[u].append([credit[u], n])

    for u, n in initial.items():
        fund(u, n)
    active = {u for u in stock if stock[u] > 1}
    loss = 0
    while active:
        arrival = defaultdict(list)
        for u in sorted(active):
            if u % 2 != lane:
                continue
            for _ in range(min(stock[u] - 1, 3)):
                k = hands[u]
                hands[u] = (k + 1) % 3
                stock[u] -= 1
                logs[u].append(k)
                v = roster[u][0][k]
                if v == sink:
                    loss += 1
                else:
                    assert v % 2 != lane
                    arrival[v].append(3 + roster[v][1].index(u))
            if stock[u] == 1:
                active.remove(u)
        for v, letters in arrival.items():
            assert len(set(letters)) == len(letters) <= 3
            logs[v].extend(sorted(letters))
            stock[v] += len(letters)
            credit[v] += len(letters)
            n = react(v, credit[v], len(letters))
            if n:
                fund(v, n)
            if stock[v] > 1:
                active.add(v)
        lane = 1 - lane
    assert {str(u): t.hex() for u, t in logs.items() if t} == case["words"]
    assert loss == case["loss"]
    return grants, stock, hands


def trigger(name):
    if name == "plain":
        return {}
    if name == "three":
        return {186: (15, 2), 145: (23, 2), 149: (23, 2), 233: (6, 1)}
    if name == "pair":
        return {186: (15, 2), 145: (23, 2), 233: (6, 1)}
    if name.startswith("other"):
        return {186: (15, int(name[5:]))}
    if name.startswith("home"):
        return {233: (6, int(name[4:]))}
    return {233: (6, {"long": 40, "survey": 320}[name])}


def primary(row, case, priority, name):
    w, start, roster = decode(row, case, priority)
    stock = {u: x[2] for u, x in start.items()}
    hands = {u: x[3] for u, x in start.items()}
    credit = {u: x[0] for u, x in start.items()}
    initial = {int(u): v for u, v in row["collar"]["grants"].items()}
    initial[46] -= 1
    initial[14] += 1
    todo = trigger(name)

    def react(v, n, _):
        if v in todo and n == todo[v][0]:
            return todo.pop(v)[1]
        return 0

    _, final, end = audit(
        case, roster, stock, hands, row["sink"], 1, initial, react, credit
    )
    assert not todo
    return w, start, roster, final, end


def secondary(record, plain, members, sink, count):
    before, _, r, final, last = plain
    roster = {int(k): v[:2] for k, v in record["roster"].items()}
    stock = {int(k): v[2] for k, v in record["roster"].items()}
    hands = {int(k): v[3] for k, v in record["roster"].items()}
    for u in roster.keys() & r.keys():
        assert (roster[u], stock[u], hands[u]) == (r[u], final[u], last[u])
    assert members <= before.keys() and all(stock[v] == 1 for v in members)
    starts = {u: [0, 0, stock[u], hands[u]] for u in roster}
    seen = defaultdict(int)

    def react(v, n, size):
        if v in members:
            seen[v] += 1
            if seen[v] <= count:
                return 3 - size
        return 0

    paid, _, _ = audit(
        record, roster, stock, hands, sink, 1, {233: 3}, react, dict.fromkeys(roster, 0)
    )
    assert {str(u): v for u, v in paid.items()} == record["paid"]
    assert all(seen[v] >= 2 for v in members)
    w = {
        int(u): S["answer"](int(u), bytes.fromhex(t), roster)
        for u, t in record["words"].items()
    }
    return matches(w, starts, sink)[1:]


def gaps_for(rc):
    return [(u, i, j) for (u, i), (v, j) in pairwise(sorted(rc)) if u == v]


def compare_prices(gaps, original, roster, a):
    # Every direction has its own variable. First exhaust direct round
    # constraints. Complete a basis by closing each edge on one tree.
    pairs = {(x[0], y[0]) for x, y in original}
    iv, _, rank, extend = quotient(original)
    members = {u for u, _ in pairs} | {v for _, v in pairs}
    assert len(pairs) == 520 and len(members) == 207
    assert rank == (213 if a else 216)
    trips = []
    for u, v in sorted(pairs):
        if u < v and (v, u) in pairs and extend(rt(u, v)):
            trips.append((u, v))
    two_way = {g: iv(*g) for g in gaps}
    assert len(trips) == (75 if a else 74)
    assert sum(x is None for x in two_way.values()) == (178 if a else 147)
    assert two_way[4, 10, 11] is None and two_way[233, 3, 4] == 6
    track = {233: {}}
    todo = [233]
    for u in todo:
        for v in sorted(roster[u][0]):
            if v in track:
                continue
            if (u, v) in pairs:
                track[v] = add(track[u], {(u, v): 1})
            elif (v, u) in pairs:
                track[v] = add(track[u], {(v, u): -1})
            else:
                continue
            todo.append(v)
    assert track.keys() == members
    loops = []
    for u, v in sorted(pairs):
        # These are deviations after subtracting R/2 per directed step.
        form = diff(add(track[u], {(u, v): 1}), track[v])
        if extend(form.copy()):
            loops.append([u, v, [[i, j, k] for (i, j), k in sorted(form.items())]])
    assert len(loops) == (26 if a else 24)
    assert rank + len(trips) + len(loops) == len(pairs) - len(members) + 1
    complete = {g: iv(*g) for g in gaps}
    assert None not in complete.values()
    return two_way, complete, dict(rounds=trips, circuits=loops)


def superpose(original, edges):
    # Distinct dates and arbitrary origins. Only the directed delays are
    # shared. Give each follow-up close a fresh name on its own reader.
    assert all(i >= 0 and j >= 0 for (_, i), (_, j) in original)
    return original + [((u, -i), (v, -j)) for (u, i), (v, j) in sorted(edges)]


def wave_comparison(arm, priority, row, returns, plain, members, original, complete):
    pairs = {(x[0], y[0]) for x, y in original}
    available = {(u, v) for u in members for v in plain[2][u][0] if v in members}
    assert len(available) == 558 and pairs <= available
    for count in (1, 2):
        record = returns[f"{arm}/{priority}/{count}"]
        cc, ee = secondary(record, plain, members, row["sink"], count)
        paid = sum(n for items in record["paid"].values() for _, n in items)
        assert paid == (340 if count == 1 else 382)
        first = defaultdict(list)
        for u, i in sorted(cc):
            if u in members and len(first[u]) < 2:
                first[u].append(i)
        labels = {(u, i): (u, j) for u, g in first.items() for j, i in enumerate(g, 1)}
        assert len(labels) == 414
        arcs = {(labels[x], labels[y]) for x, y in ee if x in labels and y in labels}
        triple = {
            (u, v)
            for u, v in available
            if ((u, 1), (v, 1)) in arcs
            and ((v, 1), (u, 2)) in arcs
            and ((u, 2), (v, 2)) in arcs
        }
        assert len(triple) == (277 if count == 1 else 279)
        assert not any((v, u) in triple for u, v in triple)
        assert len(arcs) == (835 if count == 1 else 837)
        shared = [(x, y) for x, y in arcs if (x[0], y[0]) in pairs]
        iv, _, _, _ = quotient(superpose(original, shared))
        predicted = {g: iv(*g) for g in complete}
        missing = {g for g, v in predicted.items() if v is None}
        assert len(missing) == (22 if count == 1 else 0)
        assert all(predicted[g] == v for g, v in complete.items() if g not in missing)
        if count == 1:
            short = missing
            assert (112, 28, 29) in short
            # Does continuing to read the sparse control recover these?
            iv, _, _, _ = quotient(superpose(original, ee))
            assert all(iv(*g) == v for g, v in complete.items())
        else:
            assert {frozenset(e) for e in triple} == {frozenset(e) for e in available}
            # Follow-up alone, before any transfer to the old records.
            local, _, rank, _ = quotient(sorted(arcs))
            assert rank == len(available) - len(members) + 1
            assert all(local(u, 1, 2) == 1 for u in members)
            # First closes advance by one on the oriented triples.
            heights = {233: 0}
            todo = [233]
            for u in todo:
                for v in plain[2][u][0]:
                    if v not in members:
                        continue
                    d = heights[u] + (1 if (u, v) in triple else -1)
                    if v not in heights:
                        heights[v] = d
                        todo.append(v)
                    assert heights[v] == d
            assert set(todo) == members
    return short


def baseline_checks(panel, original, rc):
    # Compare matching and the earlier elimination independently.
    _, _, old, edges, _ = L["EDGE"]["expanded"](panel)
    assert old == rc
    reverse = {v: k for k, v in rc.items()}
    assert sorted((reverse[a], reverse[b]) for a, b in edges) == original
    pivots = {}
    path, root = L["CLOSE"]["forest"](original, pivots)
    assert len(set(root.values())) == 1 and len(path) == len(rc)
    assert L["reduce_row"](add(diff(path[233, 5], path[233, 3]), R, -10), pivots) == {}
    for u, v in ((81, 112), (112, 149), (145, 186)):
        assert L["reduce_row"](diff(rt(u, v), R), pivots) == {}
    walk = [
        (233, 4),
        (186, 11),
        (149, 17 if ((186, 11), (149, 17)) in original else 18),
        (112, 34),
        (81, 49),
        (112, 36),
        (149, 19),
        (186, 12),
        (233, 5),
    ]
    assert set(pairwise(walk)) <= set(original)
    return len(pivots)


def verify(arm, priority, panel, cases, returns):
    a = arm == "A"
    row = panel[1]
    snapshots = {}
    for name in (
        ["plain", "three", "pair", "other9", "other10"]
        + ["home" + str(n) for n in range(1, 13)]
        + ["long", "survey"]
    ):
        case = cases[f"{arm}/{priority}/{name}"]
        run = primary(row, case, priority, name)
        w, start, roster, _, _ = run
        _, rc, e = matches(w, start, row["sink"])
        if name == "plain":
            plain = run
            assert w == panel[0]
            original = e
            earlier = rc
            rank = baseline_checks(panel, original, rc)
            assert rank == (212 if a else 215)
            gaps = gaps_for(rc)
            assert len(gaps) == (3616 if a else 3586)
            members = {u for u, _ in rc}
        assert all(w[u][: len(word)] == word for u, word in plain[0].items())
        assert earlier.items() <= rc.items()
        iv, z, _, _ = quotient(e)
        assert iv(233, 3, 5) == 10
        outcomes = [iv(233, i, i + 1) for i in range(2, 6)]
        fixed = name in ("three", "other10", "home12", "long", "survey")
        assert outcomes[1:3] == ([6, 4] if fixed else [None, None])
        if name == "plain":
            assert outcomes == [None] * 4
        if name == "long":
            assert outcomes == [24, 6, 4, 93 if a else None]
        if name == "three":
            assert rounds(e)[15, 18] == [145, 149, 233]
        if name == "pair":
            assert rounds(e)[15, 17] == [145, 233]
            assert z(rt(145, 186)) and z(rt(186, 233)) and not z(rt(149, 186))
        if name == "survey":
            assert outcomes == [24, 6, 4, 93 if a else 88]
            assert (iv(110, 28, 29), iv(110, 29, 30)) == (39 if a else 36, 1)
            assert iv(110, 21, 22) == 1
        if name in ("plain", "home12", "long", "survey"):
            readings = {g: iv(*g) for g in gaps}
            snapshots[name] = readings
            assert (
                sum(n is not None for n in readings.values())
                == {
                    "plain": 2903 if a else 2899,
                    "home12": 2917 if a else 2913,
                    "long": 3101 if a else 3025,
                    "survey": 3378 if a else 3317,
                }[name]
            )

    two_way, complete, basis = compare_prices(gaps, original, plain[2], a)
    short = wave_comparison(
        arm, priority, row, returns, plain, members, original, complete
    )
    out = []
    for g, v in complete.items():
        assert all(r[g] in (None, v) for r in snapshots.values())
        assert two_way[g] in (None, v)
        out.append(
            [
                *g,
                v,
                *[int(r[g] is not None) for r in snapshots.values()],
                int(two_way[g] is not None),
                int(g not in short),
            ]
        )
    print(
        arm,
        priority,
        len(complete),
        "earlier intervals identified with circuit transfer",
        flush=True,
    )
    return dict(gaps=out, **basis)


def clock():
    # Relative to the one-dimensional label 0 line. Test that every
    # required lag vanishes in the seven-vector Gram lower bound.
    times = {0: {0}, 1: {-5, 3, 2}, 2: {-3, 5, -2}}
    cross = {
        abs(t - s)
        for j in times
        for k in times
        if j != k
        for t in times[j]
        for s in times[k]
    }
    assert {2, 3, 4, 5, 6} <= cross
    for j in range(3):
        assert [((2 * j + t) % 6) // 2 for t in (0, 3, 5)] == [
            j,
            (j + 1) % 3,
            (j + 2) % 3,
        ]


def check(write=False):
    clock()
    cases = json.loads(decompress((HERE / "books.json.gz").read_bytes()))
    returns = json.loads(decompress((HERE / "returns.json.gz").read_bytes()))
    assert len(cases) == 76 and len(returns) == 8
    panels = list(L["TEST"]["R"]["H"]["panels"]())
    answers = {}
    for arm, idx in (("A", 2), ("B", 3)):
        for priority in (0, 1):
            ans = verify(arm, priority, panels[idx + 4 * priority], cases, returns)
            assert answers.setdefault(arm, ans) == ans
    raw = json.dumps(answers, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "intervals.json.gz"
    if write:
        with path.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert decompress(path.read_bytes()) == raw


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record writes once.")
    check(bool(sys.argv[1:]))
