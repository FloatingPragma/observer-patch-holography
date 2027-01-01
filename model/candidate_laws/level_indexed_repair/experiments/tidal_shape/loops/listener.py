"""Read return positions from neighbours and cross-check two registered clock marks."""

from bisect import bisect_left
from collections import Counter, defaultdict, deque
from itertools import groupby
import json
from gzip import decompress
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
S = run_path(str(HERE / "source.py"))
TARGET = 27
STATIONS = (0, 5, 10, 12, 14, 25, 31, 42, 44, 46, 50, 67, 69, 71, 94, 96, 98, 100)


def constraints(exterior, immediate):
    """Blocks use only local signs and payment identities among the supplied readers."""
    joined = defaultdict(list)
    order = []
    issued = {}
    arrivals = {}
    for u, word in exterior.items():
        counts = Counter()
        previous = None
        count = 0
        for incoming, run in groupby(word, lambda item: item[0]):
            group = list(run)
            if incoming:
                assert len(group) <= 3 and len(set(group)) == len(group)
            for first in range(0, len(group), 3):
                batch = group[first : first + 3]
                count += 1
                here = (u, count)
                # An issue after a receipt is at the next opportunity.
                if previous is not None:
                    last, mode = previous
                    if immediate and mode:
                        assert not incoming
                        joined[last].append((here, 1))
                        joined[here].append((last, -1))
                    else:
                        order.append((last, here))
                previous = here, incoming
                for _, v in batch:
                    counts[incoming, v] += 1
                    number = counts[incoming, v]
                    key = (v, u, number) if incoming else (u, v, number)
                    if v == TARGET:
                        arrivals[u, number, incoming] = here
                    if v in exterior:
                        if key in issued:
                            other = issued.pop(key)
                            joined[other].append((here, 0))
                            joined[here].append((other, 0))
                        else:
                            issued[key] = here
    assert not issued
    return joined, order, arrivals


def separation(exterior, immediate=True):
    """Lower bounds on differences of service positions, never elapsed times."""
    joined, order, arrivals = constraints(exterior, immediate)
    # Contract exact relations first. Each component can be translated.
    owner = {}
    offset = {}
    for u, word in exterior.items():
        for j in range(1, len(word) + 1):
            node = (u, j)
            if node in owner:
                continue
            owner[node] = node
            offset[node] = 0
            stack = [node]
            while stack:
                v = stack.pop()
                for w, delta in joined[v]:
                    if w not in owner:
                        owner[w] = node
                        offset[w] = offset[v] + delta
                        stack.append(w)
                    assert offset[w] == offset[v] + delta
    edges = defaultdict(dict)
    for v, w in order:
        i, j = owner[v], owner[w]
        weight = 1 + offset[v] - offset[w]
        if i == j:
            assert weight <= 0
        elif j not in edges[i] or weight > edges[i][j]:
            edges[i][j] = weight

    def paths(start):
        best = {start: 0}
        todo = deque([start])
        pending = {start}
        while todo:
            u = todo.popleft()
            pending.remove(u)
            for v, d in edges[u].items():
                value = best[u] + d
                if v not in best or best[v] < value:
                    assert value <= 3 * len(owner)
                    best[v] = value
                    if v not in pending:
                        todo.append(v)
                        pending.add(v)
        return best

    matrix = {s: paths(s) for s in {owner[v] for v in arrivals.values()}}
    return {
        (a, b): matrix[owner[u]][owner[v]] + offset[v] - offset[u]
        for a, u in arrivals.items()
        for b, v in arrivals.items()
        if a != b and owner[v] in matrix[owner[u]]
    }, tuple(arrivals)


def forecast(model, priority):
    """Priorities break a tie only when a common receiving block is possible."""
    bounds, all_keys = model
    keys = [a for a in all_keys if not a[2]]
    n = len(keys)
    places = {u: j for j, u in enumerate(priority)}

    def before(a, b):
        return bounds.get((a, b), -1) >= int(places[a[0]] >= places[b[0]])

    return {
        a[:2]: (
            1 + sum(before(b, a) for b in keys),
            n - sum(before(a, b) for b in keys),
        )
        for a in keys
    }


def stamps(model):
    """Bound 27's own credit at each departure to 12 using only exterior blocks."""
    bounds, keys = model
    reads = [b for b in keys if not b[2]]
    return {
        a[1]: (
            sum(bounds.get((b, a), -1) >= 0 for b in reads),
            sum(bounds.get((a, b), -1) < 0 for b in reads),
        )
        for a in keys
        if a[0] == 12 and a[2]
    }


def delivered(book, front, base):
    at = [i for i, peer in enumerate(v for inc, v in book if inc) if peer == 27]
    return {i + 1: max(0, front[t] - base) for i, t in enumerate(at)}


def checkpoints(word, front):
    seen = 0
    out = []
    for incoming, run in groupby(word, lambda x: x[0]):
        if incoming:
            seen += len(list(run))
            out.append((seen, front[seen - 1]))
    return out


def actual(word):
    counts = Counter()
    ranks = {}
    for incoming, v in word:
        if incoming:
            counts[v] += 1
            ranks[v, counts[v]] = 1 + len(ranks)
    return ranks


def verify_model(pred, ranks):
    assert pred.keys() == ranks.keys()
    assert all(lo <= ranks[k] <= hi for k, (lo, hi) in pred.items())
    return sum(lo == hi for lo, hi in pred.values())


def marks(books):
    # Reconstruct post-cut marks solely by matching directed occurrences.
    # Subtract opening credits: every old mark is at most the opening value.
    pending = defaultdict(deque)
    cursors = Counter()
    local = {u: [0, 0] for u in books}
    result = {12: [], 27: []}
    todo = deque(books)
    while todo:
        u = todo.popleft()
        while cursors[u] < len(books[u]):
            receive, v = books[u][cursors[u]]
            if receive:
                if not pending[v, u]:
                    break
                x, y = pending[v, u].popleft()
                local[u][0] = max(x, local[u][0])
                local[u][1] = max(y, local[u][1])
                if u in result:
                    i = int(u == 27)
                    local[u][i] += 1
                    result[u].append(local[u][1 - i])
            elif v in books:
                pending[u, v].append(tuple(local[u]))
                todo.append(v)
            cursors[u] += 1
    assert all(cursors[u] == len(w) for u, w in books.items())
    assert not any(pending.values())
    return result


def echoes(front, base, home, left, right, exact=False):
    def first(x, t):
        j = bisect_left(front[39 - x], t)
        if j == len(front[39 - x]) or (exact and front[39 - x][j] != t):
            return None
        return base[39 - x] + 1 + j

    result = []
    while left < right:
        mid = first(home, left)
        if mid is None:
            break
        back = first(39 - home, mid)
        if back is None or back > right:
            break
        assert back > left
        result.append((left, mid, back))
        left = back
    return result


def decode(row, saved, kind, reverse):
    roster = {int(u): v for u, v in row["roster"].items()}
    start = {int(u): v for u, v in row["start"].items()}
    case = saved[kind]
    for k, (a, b, t) in case.get("extra", {}).items():
        roster[int(k)] = [a, b]
        start[int(k)] = t
    funds = {int(h): n for h, n in row["collar"]["grants"].items()}
    if kind == "moved":
        funds[46] -= 1
        funds[14] += 1
    trial = row[kind] if kind == "collar" else case
    words = trial["words"].copy()
    if reverse:
        words["27"] = case["reversed"]["word"]
        roster[27] = [roster[27][0], roster[27][1][::-1]]
    opening = {s: start[int(s)][2:] for s in words}
    original = dict(opening=opening, words=words, loss=trial["loss"])
    replay = S["settle"](roster, row["sink"], original, funds)
    books = {u: S["answer"](u, w, roster) for u, w in replay.items()}
    visible = {27}
    for _ in range(3):
        visible.update({v for h in visible for v in roster[h][0]})
    assert visible - {27} == set(STATIONS)
    assert all(start[h][2] == 1 for h in visible)
    fronts = (case["reversed"] if reverse else case)["front"]
    front = {int(k): v for k, v in fronts.items()}
    base = {k: start[k][0] for k in front}
    known = marks(books)
    assert all(known[u] == [max(0, z - base[39 - u]) for z in front[u]] for u in front)
    return books, tuple(roster[27][1]), front, base


def check():
    rows = json.loads(decompress((HERE / "source.json.gz").read_bytes()))
    saved = json.loads(decompress((HERE / "listener.json.gz").read_bytes()))
    # Regression checks on the reported totals, separate from the predictor.
    expected = {
        ("collar", False): (104, 92, 29, 92, 64, 33, 37),
        ("collar", True): (104, 94, 22, 95, 62, 34, 37),
        ("moved", False): (105, 91, 24, 91, 64, 33, 38),
        ("moved", True): (102, 90, 19, 90, 56, 32, 37),
    }
    for k in (S["A"], S["B"], S["C"]):
        for kind in ("collar", "moved"):
            books, pri, front, base = decode(rows[k], saved[k], kind, False)
            exterior = {u: books[u] for u in STATIONS}
            model = separation(exterior)
            pred = forecast(model, pri)
            stamp = stamps(model)
            changed = forecast(model, pri[::-1])
            ablated = forecast(separation(exterior, False), pri)
            short = forecast(separation({u: exterior[u] for u in pri}), pri)
            r, back, other, _ = decode(rows[k], saved[k], kind, True)
            assert back == pri[::-1] and all(exterior[u] == r[u] for u in STATIONS)
            ranks = actual(books[27])
            alternate = actual(r[27])
            hits = verify_model(pred, ranks)
            flips = verify_model(changed, alternate)
            weak = verify_model(ablated, ranks)
            assert not verify_model(short, ranks)
            assert 2 * hits >= len(ranks)
            shift = sum(
                lo == hi and a == b and a != lo
                for key, (lo, hi) in pred.items()
                for a, b in [changed[key]]
            )
            assert shift > 0
            for home in (12, 27):
                assert checkpoints(books[home], front[home]) == checkpoints(
                    r[home], other[home]
                )
            received = delivered(books[12], front[12], base[27])
            assert received == delivered(r[12], other[12], base[27])
            held = verify_model(stamp, received)
            assert (len(ranks), hits, weak, flips, shift, held, len(stamp)) == expected[
                kind, k == S["B"]
            ]
            print(
                "stamps",
                held,
                len(stamp),
                [stamp[i] for i in (25, 26, 27, 28)],
            )
            print(k, kind, len(ranks), hits, weak, flips, shift)
            if kind == "collar":
                key = (12, 27 if k == S["B"] else 26)
                print("rank, reverse", pred[key], changed[key])
                if k == S["A"]:
                    spans = [
                        (27, 174, 176),
                        (27, 176, 180),
                        (12, 224, 225),
                        (12, 225, 230),
                    ]
                    local = [(i, v) for i, (inc, v) in enumerate(books[27]) if inc]
                    a, b = (local[j - base[27] - 1][0] for j in (174, 176))
                    assert b == a + 2  # no intervening issue in the sliding interval
                    assert echoes(front, base, 27, 179, 180, True) == [(179, 230, 180)]
                    for reading in (front, other):
                        for exact in (False, True):
                            values = [echoes(reading, base, *p, exact) for p in spans]
                            print(exact, values)
                            if not exact:
                                assert list(map(len, values)) == [0, 2, 1, 1]
                            else:
                                assert list(map(len, values)) == [
                                    0,
                                    1,
                                    int(reading is other),
                                    0,
                                ]


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
