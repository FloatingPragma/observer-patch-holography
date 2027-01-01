"""Trace the first pulse through actual delivered counter marks before F's next gate."""

from collections import Counter, defaultdict, deque
from gzip import decompress
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path

C = run_path(str(Path(__file__).with_name("choice.py")))
LIMIT = 155


def past(chart, words, f, p):
    """Smallest FIFO-closed prefix ending at F's 64th receipt from P."""
    slot = chart[f][1].index(p) + 3
    stop = [i for i, op in enumerate(words[f], 1) if op == slot][63]
    target, todo, issues = {f: stop}, [f], {}
    while todo:
        u = todo.pop()
        for door, count in Counter(
            op - 3 for op in words[u][: target[u]] if op >= 3
        ).items():
            v = chart[u][1][door]
            if (v, u) not in issues:
                slot = chart[v][0].index(u)
                issues[v, u] = [i for i, op in enumerate(words[v], 1) if op == slot]
            need = issues[v, u][count - 1]
            if target.get(v, 0) < need:
                target[v] = need
                todo.append(v)
    assert target[f] == stop
    return {u: words[u][:n] for u, n in target.items()}


def replay(chart, words, readers, marks, f, p):
    """Independently propagate counters on the past alone, leaving exit payments queued."""
    at_gate = []
    seen = dict.fromkeys(words, (0, 0))
    trace = {i: [] for i in readers}
    messages = defaultdict(deque)
    position = Counter()
    todo = deque(words)
    active = set(todo)
    while todo:
        i = todo.popleft()
        active.remove(i)
        while position[i] < len(words[i]):
            op = words[i][position[i]]
            if op < 3:
                j = chart[i][0][op]
                if j in words:
                    messages[i, j].append(seen[i])
                    if j not in active:
                        active.add(j)
                        todo.append(j)
            else:
                j = chart[i][1][op - 3]
                if not messages[j, i]:
                    break
                a, b = messages[j, i].popleft()
                x, y = seen[i]
                x, y = max(a, x), max(b, y)
                if i == readers[0]:
                    x += 1
                    trace[i].append(y)
                elif i == readers[1]:
                    y += 1
                    trace[i].append(x)
                seen[i] = (x, y)
                if i == f and j == p:
                    at_gate.append(seen[i])
            position[i] += 1
    assert all(position[i] == len(word) for i, word in words.items())
    for j, i in enumerate(readers):
        assert trace[i] == marks[j][: len(trace[i])]
    assert seen[f] == tuple(len(trace[i]) for i in readers)
    assert len(at_gate) == 64
    return at_gate


def cells(panel, observer):
    """Local prefix classes, with no preparation or other reader as input."""
    groups = [defaultdict(list) for _ in range(LIMIT)]
    for i, (words, marks) in enumerate(panel):
        w = words[observer]
        ends = [pos for pos, op in enumerate(w, 1) if op >= 3]
        assert len(ends) == len(marks[observer]) >= LIMIT
        for j, end in enumerate(ends[:LIMIT]):
            groups[j][w[:end], tuple(marks[observer][: j + 1])].append(i)
    return [list(g.values()) for g in groups]


def deadlines(classes, panel, labels, previous):
    # A whole indistinguishable cell must qualify. Preserve the earlier result.
    out = [[None] * len(panel) for _ in range(2)]
    for i in (0, 1):
        for n, partition in enumerate(classes[i], 1):
            for cell in partition:
                if out[i][cell[0]] is not None:
                    assert all(out[i][j] is not None for j in cell)
                    continue
                if previous is None:
                    if len({labels[j][1][0] for j in cell}) != 1:
                        continue
                else:
                    if max(previous[i][j] for j in cell) > n:
                        continue
                    mark = panel[cell[0]][1][i][n - 1]
                    if max(previous[1 - i][j] for j in cell) > mark:
                        continue
                for j in cell:
                    out[i][j] = n
    assert all(all(row) for row in out)
    return out


def check(lab):
    readers = lab["u"], lab["w"]
    w = readers[1]
    f, p = lab["sites"][5], lab["sites"][0]
    chart = {int(k): v for k, v in lab["chart"].items()}
    labels = list(product(range(8), sorted(C["COMMANDS"])))
    panel, limits, cuts, reach = [], [], {}, []
    for q, cmd in labels:
        run = lab["runs"][str(q) + cmd]
        words = {int(k): bytes.fromhex(v) for k, v in run["words"].items()}
        marks = run["marks"]
        history = past(chart, words, f, p)
        reach.append(replay(chart, history, readers, marks, f, p))
        limits.append(reach[-1][-1])
        # Change the second instruction at fixed q and first instruction.
        key = q, cmd[0]
        if key in cuts:
            assert history == cuts[key]
        else:
            cuts[key] = history
        panel.append((tuple(words[i] for i in readers), marks))
    assert len(cuts) == 16
    for i in range(0, 32, 4):
        assert len({pair[0][1] for pair in panel[i : i + 4]}) == 1

    extent = [(min(values), max(values)) for values in zip(*limits, strict=True)]
    assert extent == ([(134, 137), (90, 90)] if w == 663001 else [(120, 123), (71, 71)])
    at_f = {}
    for label, history in cuts.items():
        key = history[f]
        assert at_f.setdefault(key, label) == label
    print(w, "past at F", extent, "distinct local prefixes at F", len(at_f))

    classes = [cells(panel, j) for j in (0, 1)]
    ends = None
    counts = []
    guarantees = []
    while True:
        ends = deadlines(classes, panel, labels, ends)
        inside = [x <= a and y <= b for x, y, (a, b) in zip(*ends, limits, strict=True)]
        assert inside[::2] == inside[1::2]
        counts.append(sum(inside))
        if all(inside):
            first = [
                next(g for g, (a, b) in enumerate(series, 1) if a >= x and b >= y)
                for x, y, series in zip(*ends, reach, strict=True)
            ]
            guarantees.append(max(first))
            if len(counts) <= 2:
                print("First arrivals at F", Counter(first))
        bounds = [(min(v), max(v)) for v in ends]
        print(w, "level", len(counts) - 1, "both", counts[-1], "receipt ranges", bounds)
        if not any(inside):
            break
        assert len(counts) <= 17
    expected = (
        [32] * 13 + [26, 14, 2, 0] if w == 663001 else [32] * 11 + [30, 28, 16, 2, 0]
    )
    print("All histories by F receipt", guarantees)
    assert guarantees == (
        [39, 43, 45, 47, 49, 51, 53, 55, 56, 59, 61, 62, 64]
        if w == 663001
        else [38, 43, 44, 46, 48, 51, 54, 55, 59, 61, 64]
    )
    assert counts == expected
    return w


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    raw = decompress((C["OUTSIDE"] / "books.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == C["DIGEST"]
    assert sorted(check(lab) for lab in json.loads(raw)) == [663001, 1728335]
    print("64 FIFO cuts, 32 matched continuations, both receipt clocks checked")
