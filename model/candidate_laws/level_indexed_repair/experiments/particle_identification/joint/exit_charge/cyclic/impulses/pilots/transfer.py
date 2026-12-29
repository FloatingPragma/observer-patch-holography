"""Check the catcher alone and independently bound every unprepared door."""

from collections import Counter
from itertools import product
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
READER = runpy.run_path(str(HERE / "read.py"))
LEVELS = runpy.run_path(str(HERE.parents[1] / "levels/read.py"))
TRIALS = ("direct", "return", "dark")


def placements(graph, rings):
    for j, (ring, rim) in enumerate(rings):
        for i in (0, 3):
            c = rim[i+1]
            pair = [v for v in graph[c] if v != ring[i+1]]
            for flip in range(2):
                p, s = pair[flip], pair[1-flip]
                drivers = [v for v in graph[s] if v != c]
                yield (j, i, flip), (ring, i, c, p, s, *drivers)


def opening(graph, mount, arm):
    ring, i, c, p, s, x, y = mount
    a, m, tip = ring[i:i+3]
    assert len(set(ring) | {c, p, s, x, y}) == 11
    stock = {u: 1 for u in ring}
    stock[a] += int(arm != "dark")
    # Include the empty catcher so the envelope retains its prepared door.
    stock.update({c: 0, p: 10, s: 1, x: 7, y: 7})
    fixed = {a: graph[a].index(m), m: graph[m].index(c if arm == "direct" else tip),
             tip: graph[tip].index(m), c: (graph[c].index(m) + 1) % 3, s: graph[s].index(c)}
    return stock, fixed


def envelope(graph, stock, fixed, steps):
    """Overestimate each future local possibility, dropping joint constraints."""
    active = {u: {(n, fixed[u])} if u in fixed else set(product([n], range(3)))
              for u, n in stock.items()}
    for lane in range(steps):
        bounds = {}
        lower, upper = Counter(), Counter()
        for u, states in list(active.items()):
            if u % 2 != lane % 2 or not any(n > 1 for n, _ in states):
                continue
            next_states = set()
            count = Counter()
            for n, h in states:
                paid = min(3, max(0, n-1))
                next_states.add((n-paid, (h+paid) % 3))
                for k in range(paid):
                    count[graph[u][(h+k) % 3]] += 1
            active[u] = next_states
            for v, multiplicity in count.items():
                if v not in graph:
                    continue
                required = int(multiplicity == len(states))
                bounds[u, v] = (required, 1)
                lower[v] += required
                upper[v] += 1
        for v, hi in upper.items():
            prior = active.get(v, {(0, d) for d in range(3)})
            active[v] = {(n+extra, d) for n, d in prior for extra in range(lower[v], hi+1)}
        yield bounds


def forces(graph, mount, arm):
    """Only proof indices use the lanes. Witnesses will read local contacts."""
    ring, i, c, p, s, x, y = mount
    a, m, tip = ring[i:i+3]
    stock, fixed = opening(graph, mount, arm)
    direct = 1 + a % 2
    late = direct + 2
    stop = {"direct": direct, "return": late, "dark": late+1}[arm]
    for k, bounds in enumerate(envelope(graph, stock, fixed, stop+1)):
        def exact(u, v, expected):
            return bounds.get((u, v), (0, 0)) == (int(expected),) * 2

        if k <= late:
            if not exact(p, c, k % 2 == direct % 2) or not exact(s, c, k in (direct, late)):
                return False
            # The first exchange distinguishes the arrivals only if C
            # has spent before the late receipt and never before the early one.
            for v in (p, s):
                first = graph[c][fixed[c]] == v
                due = k == direct+1 and (first or a % 2 == 1)
                if not exact(c, v, due):
                    return False
        if not exact(c, m, arm == "dark" and k == stop):
            return False
        if not exact(m, c, arm != "dark" and k == stop):
            return False
        if arm != "dark":
            # Certify the unperturbed route before the last issue to C.
            if not exact(a, m, k == a % 2):
                return False
            if not exact(m, tip, arm == "return" and k == direct):
                return False
            if not exact(tip, m, arm == "return" and k == direct+1):
                return False
            if k < a % 2 and any(not exact(v, a, False) for v in graph[a]):
                return False
            if k < stop and any(not exact(v, tip, False) for v in graph[tip] if v != m):
                return False
    return True


def score(graph, mount, frame, reverse):
    ring, i, c, p, s, x, y = mount
    a, m, tip = ring[i:i+3]
    # Read the gate before using the calibration, path or trial label.
    words = []
    for u, raw in frame.items():
        v = int(u)
        slots = sorted((w for w in graph[v] if w in graph), reverse=reverse)
        word = []
        for b in bytes.fromhex(raw):
            assert b < 6
            word.append((b < 3, graph[v][b] if b < 3 else slots[b-3]))
        words.append((v, word))
    books = dict(words)
    answer = READER["gate"](books[c], m)
    if answer in TRIALS:
        stock, fixed = opening(graph, mount, answer)
        READER["check_opening"](books, stock, {u: graph[u][d] for u, d in fixed.items()})
    issues, receipts = Counter(), Counter()
    for u, word in books.items():
        for issue, v in word:
            if issue and v in graph:
                issues[u, v] += 1
            elif not issue:
                receipts[v, u] += 1
    assert issues == receipts
    if answer in ("direct", "return"):
        late = int(answer == "return")
        order = sorted(graph[c], reverse=reverse)
        assert READER["reading"](books[c], m, p, order) == late + a % 2
        assert READER["reading"](books[c], m, s, order) == late
        mid = [(False, a)]
        if late:
            mid.extend([(True, tip), (False, tip)])
            assert books[tip][:2] == [(False, m), (True, m)]
        mid.append((True, c))
        assert books[a][0] == (True, m) and books[m][:len(mid)] == mid
    return answer


def check():
    data = READER["load"](HERE / "whole.json.gz")
    totals = Counter()
    for level in (1, 2):
        graph, _, rings = LEVELS["fixtures"](level)
        blocks = data[str(level)]
        enrolled = set()
        for (j, i, flip), mount in placements(graph, rings):
            key = f"{j}/{i}/{flip}"
            enrolled.add(key)
            rows = blocks[key]
            if any(u not in graph for u in mount[-2:]):
                assert rows is None
                totals[level, "unavailable"] += 1
                continue
            reverse = bool(flip)
            for record, arm in zip(rows, TRIALS, strict=True):
                answer = score(graph, mount, record, reverse)
                assert answer == arm, (level, key, arm, answer)
                totals[level, "correct"] += 1
                totals[level, "forced"] += int(forces(graph, mount, arm))
        assert enrolled == blocks.keys()
    assert totals == Counter({
        (1, "correct"): 492, (1, "forced"): 492, (1, "unavailable"): 4,
        (2, "correct"): 3336, (2, "forced"): 3336,
    })
    return totals


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(check())
