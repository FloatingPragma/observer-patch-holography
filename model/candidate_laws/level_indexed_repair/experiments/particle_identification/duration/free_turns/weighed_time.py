"""An independently priced return interval on the nine-reply B release."""

from collections import Counter, defaultdict
from itertools import combinations, groupby, pairwise, product
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
A = run_path(str(HERE / "payer_time.py"))
R = A["C"]["R"]
add, through = A["add"], A["through"]
N, K, B = R["N"], R["K"], R["B"]
PERIODS = (5, 13, 27, 45, 67, 95, 125, 163)
# Single-payer rebound absent from all the calibration circuits.
FREE = (33358340, 33358343, (33358340,), 33358340, 1, 0)


def thin(rows):
    """Select a smaller set of genuine equations. This is only a speedup.

    Independence modulo two is sufficient to keep a row. A discarded row may
    still matter over the rationals. Every positive inference below uses the
    original integer rows and exact rational elimination.
    """
    bits, pivots = {}, {}
    for row in sorted(rows, key=len):
        n = 0
        for key, value in row.items():
            if value % 2:
                n ^= 1 << bits.setdefault(key, len(bits))
        while n:
            j = n.bit_length()
            if j not in pivots:
                pivots[j] = n
                yield row
                break
            n ^= pivots[j]


def train(chart, pulses):
    def panels():
        for seed in range(194, 212):
            books = pulses[str(seed)]
            panel = list(A["passages"](chart, books, set(chart)))
            witness(chart, books, panel)
            yield panel

    def select(rows):
        assert len(rows) == 105184
        # Check this on all equations, before any pruning.
        assert all(FREE not in row for row in rows)
        return thin(rows)

    inputs = list(panels())
    assert sum(map(len, inputs)) == 284979
    cal = A["Calibration"](*inputs, select=select)
    books = pulses["194"]
    unit, h = standards(chart, books, A["passages"](chart, books, set(chart)))
    assert cal.implies(add(through([K, N, K, N]), unit, -1))
    return cal, unit, h


def witness(chart, books, panel):
    """Prove strict ordering is possible without using fitted dates as measurements."""
    graph = defaultdict(list)
    for a, b, (p, u, _, v, _, _), _ in panel:
        lag = 16 + chart[v][1].index(u) - chart[u][1].index(p)
        graph[a].append((b, lag))
        graph[b].append((a, -lag))
    # One free shift per connected component of receipt equalities.
    root, offset = {}, {}
    for start in graph:
        if start in root:
            continue
        queue = [start]
        root[start], offset[start] = start, 0
        for a in queue:
            for b, lag in graph[a]:
                if b not in root:
                    queue.append(b)
                    root[b], offset[b] = start, offset[a]+lag
                assert root[b] == start and offset[b] == offset[a]+lag
    bounds = {}

    def before(a, b):
        key = root.get(a, a), root.get(b, b)
        need = 1 + offset.get(a, 0) - offset.get(b, 0)
        if key[0] == key[1]:
            assert need <= 0
        elif key not in bounds or bounds[key] < need:
            bounds[key] = need

    for address, word in books.items():
        u = int(address)
        out, inc = chart[u]
        sent, heard = Counter(), Counter()
        previous = None
        for op in bytes.fromhex(word):
            if op < 3:
                v = out[op]
                sent[v] += 1
                current = (u, v, sent[v], "issue")
                if v != -1:
                    before(current, current[:3])
            else:
                p = inc[op-3]
                heard[p] += 1
                current = (p, u, heard[p])
            if previous is not None:
                before(previous, current)
            previous = current
    shift = {e: 0 for key in bounds for e in key}
    for _ in range(len(shift)+1):
        changed = False
        for (a, b), delta in bounds.items():
            if shift[b] < shift[a]+delta:
                shift[b] = shift[a]+delta
                changed = True
        if not changed:
            return
    raise AssertionError("Incompatible local order")


def cycles(u, ring):
    """Check all short cycles on the neighbours used by the flight."""
    for a in ring:
        yield through([a, u, a, u]), 1
    for a, b in combinations(ring, 2):
        yield add(through([a, u, b, u]), through([b, u, a, u])), 2
    if len(ring) == 3:
        a, b, c = ring
        for x, y in ((b, c), (c, b)):
            row = add(through([a, u, x, u]), through([x, u, y, u]))
            yield add(row, through([y, u, a, u])), 3


def stars(cal, unit, path):
    neighbours = defaultdict(set)
    for u, v in pairwise(path):
        neighbours[u].add(v)
    assert Counter(map(len, neighbours.values())) == {1: 14, 2: 12, 3: 96}
    missing = Counter()
    for u, ring in neighbours.items():
        for row, n in cycles(u, sorted(ring)):
            if FREE in row:
                missing[u] += 1
            else:
                assert cal.implies(add(row, unit, -n)), (u, n)
    return missing


def flight_books():
    data = R["load"]("bond.json.gz", "528d173c1248b95cd4238e9143caff463e65e33235765082def9c3e8f5fa4fd1")
    books = data["0"]["runs"]["flight/0/9"]["books"]
    assert books == data["0"]["runs"]["local/0/9"]["books"]
    return books


def original_chart():
    original = R["load"]("edge.json.gz", "cff2f3179f302868bcdf9b24dbd27b422aabef6dcfdd74cf6d39ce6312c0e9b3")
    return {int(k): pair for k, pair in original["0"]["chart"].items()}


def compare_flight(cal, unit, chart):
    books = flight_books()
    original = original_chart()
    for key in books:
        doors, order = original[int(key)]
        ports = [-1 if v == 33358365 else v for v in doors]
        assert chart[int(key)] == [ports, [-1 if v is None else v for v in order]]
    path = R["follow"](chart, books, N)
    live = list(A["passages"](chart, books, set(chart), launch=True))
    witness(chart, books, live)
    assert R["local_clocks"](chart, books)[1][K, N] == list(range(1, 26, 3))
    marks = [i for i, edge in enumerate(pairwise(path), 1) if edge == (K, N)]
    assert len(marks) == 9
    for (i, j), n in zip(pairwise(marks), PERIODS, strict=True):
        legs = Counter(pairwise(path[i:j+1]))
        assert len(legs) == 2*n and all(legs[v, u] == 1 for u, v in legs)
        row = through(path[i-1:j+1])
        assert FREE not in row
        assert cal.implies(add(row, unit, -n))
    return path, marks, books


def equal_gaps(path, marks):
    # All unspecified delays are one. Only the seven rebounds below change.
    extra = {(N, B): 316, (B, 32674315): 300, (32674318, 32674313): 272,
             (32674313, 32676880): 236, (32676880, 32676977): 192,
             (32676977, 32676982): 136, (32676982, 32676981): 76}
    for i, j in pairwise(marks):
        triples = zip(path[i-1:j-1], path[i:j], path[i+1:j+1], strict=True)
        assert sum(1 + (extra.get((p, u), 0) if p == v else 0) for p, u, v in triples) == 326


def special(chart, books):
    """Where could a delay responsive to one more intake change a span?"""
    out, inc = chart[K]
    history = []
    sent = 0
    for credit, group in groupby(bytes.fromhex(books[str(K)]), lambda x: x >= 3):
        ops = list(group)
        if credit:
            history.append(tuple(inc[x-3] for x in ops))
        else:
            if history[-2:] == [(N,), (N,)] and len(ops) == 1 and out[ops[0]] == 32674307:
                yield sent
            sent += len(ops)


def standards(chart, books, panel):
    _, credit, _ = R["local_clocks"](chart, books)
    assert credit[K, N][1:3] == [7, 10] and credit[B, N][3] == 9
    idx = {(a, b): k for a, b, k, _ in panel}
    start, reply, end = (K, N, 2), (N, K, 3), (K, N, 3)
    unit = {idx[start, reply]: 1, idx[reply, end]: 1}
    exit_ = (N, K, 4)
    h = {idx[(B, N, 4), exit_]: 1, idx[end, exit_]: -1}
    return unit, h


def forks(chart, other):
    """Shortest reversed path to each ancestor, using only the other books."""
    assert str(N) not in other
    parents = defaultdict(list)
    for a, b, term, _ in A["local_passages"](chart, other, set(chart)):
        if a[0] != N:
            parents[b].append((a, term))
    arms = defaultdict(lambda: defaultdict(list))
    for tip in sorted(parents):
        if tip[1] != N or tip[0] not in (B, K):
            continue
        queue = [(tip, ())]
        seen = {tip}
        for v, path in queue:
            if len(path) == 8:
                continue
            for w, term in parents.get(v, []):
                if w not in seen:
                    seen.add(w)
                    branch = path + (term,)
                    arms[w][tip[0]].append((tip[2], branch))
                    queue.append((w, branch))
    pairs = defaultdict(list)
    for pair in arms.values():
        for (i, left), (j, right) in product(pair[B], pair[K]):
            pairs[i, j].append((left, right))
    return pairs


def predict(cal, unit, h, branches):
    for left, right in sorted(branches, key=lambda x: len(x[0])+len(x[1])):
        m, odd = divmod(len(right)-len(left), 2)
        assert not odd
        diff = add(dict(Counter(right)), Counter(left), -1)
        if cal.implies(add(add(diff, h, -1), unit, -m)):
            return m
    return None


def blind(cal, unit, h, chart, other):
    pairs = forks(chart, other)
    calls = {}
    for pair, branches in pairs.items():
        m = predict(cal, unit, h, branches)
        if m is not None:
            # Rival rule reads path lengths and N's installed priority only.
            early = chart[N][1].index(B) < chart[N][1].index(K)
            for left, right in branches:
                rival = early if len(left) == len(right) else len(left) < len(right)
                assert rival == (m >= 0)
        calls[pair] = m
    return calls


def compare(calls, left, right):
    for (i, j), m in calls.items():
        if m is not None:
            assert left[i-1] != right[j-1]
            assert (left[i-1] < right[j-1]) == (m >= 0)


def targets():
    """Choose calibration sites using the previously published nine-reply path."""
    path = R["follow"](original_chart(), flight_books(), N)
    last = {}
    replies = [i for i, edge in enumerate(pairwise(path), 1) if edge == (K, N)]
    assert len(replies) == 9
    for i in range(1, replies[-1]):
        p, u, v = path[i-1:i+2]
        if last.get(u) == p:
            yield p, u, v
        last[u] = p


def archive():
    return R["load"]("weighed_pulses.json.gz",
                     "708816b97c62e8e0a53eb1ac44fb21cbf788133f9a8c572663eeae3e2dd0a74c")


def main():
    data = archive()
    chart = {int(u): pair for u, pair in data["chart"].items()}
    pulses = data["pulses"]
    assert set(pulses) == {str(i) for i in range(194, 215)}
    cal, unit, h = train(chart, pulses)
    path, marks, flight = compare_flight(cal, unit, chart)
    assert stars(cal, unit, path[marks[-2]:marks[-1]+1]) == {33358340: 2, 33358343: 1}
    equal_gaps(path, marks)
    assert list(special(chart, flight)) == [1]
    assert path[7:9] == [K, 32674307] and marks[0] < 7 < marks[1]
    hist, seen = Counter(), set()
    for seed, count in zip(range(212, 215), (87, 142, 146), strict=True):
        books = pulses[str(seed)]
        other = {k: v for k, v in books.items() if int(k) != N}
        calls = blind(cal, unit, h, chart, other)
        assert len(calls) == count and None not in calls.values()
        assert sum(m >= 0 for m in calls.values()) == {212: 49, 213: 80, 214: 85}[seed]
        _, credit, _ = R["local_clocks"](chart, books)
        compare(calls, credit[B, N], credit[K, N])
        panel = list(A["passages"](chart, books, set(chart)))
        witness(chart, books, panel)
        seen.update(k for _, _, k, _ in panel)
        assert (calls[4, 4], credit[B, N][3], credit[K, N][3]) == (
            (0, 12, 13) if seed == 212 else (-1, 12, 10))
        hist.update(calls.values())
    # The order tests alone would miss terms needed on every gap.
    assert [len(through(path[i-1:j+1]).keys() - seen) for i, j in pairwise(marks)] == [
        2, 1, 1, 1, 2, 2, 2, 3]
    assert not any(list(special(chart, pulse)) for pulse in pulses.values())
    assert hist == {-3: 53, -2: 49, -1: 59, 0: 56, 1: 52, 2: 56, 3: 50}
    network = run_path(str(HERE / "weighed_network.py"))["network"]
    network(cal, unit, chart, path, marks, FREE, witness)
    print("Gaps in measured returns", PERIODS)
    print("Ordered", sum(hist.values()), "pairs across three withheld books.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
