"""Project all possible admission cuts until the two release stocks run low."""

from collections import Counter, deque
from pathlib import Path
from runpy import run_path

R = run_path(str(Path(__file__).resolve().with_name("read.py")))
D, X = R["D"], R["X"]
PAID = ("DSS", "DDS", "SDS")


def step(key):
    lane, h, cash, i, j, label, count = key
    h = list(h)
    q = list(cash)
    w = ["", ""]
    deliver = [0] * 39
    for u in range(lane, 38, 2):
        loaded = u == 1 or (u == 0 and count == 2)
        for _ in range(3 if loaded else min(3, q[u])):
            v = D[u][h[u]]
            h[u] = (h[u] + 1) % 3
            if not loaded:
                q[u] -= 1
            if u in (32, 33):
                w[u - 32] += "-"
            deliver[v] += 1
    for v, n in enumerate(deliver[:38]):
        if v != 1:
            q[v] += n
        if v in (32, 33):
            w[v - 32] += "+" * n
    count = min(2, count + deliver[0])
    if count == 2:
        q[0] = 0
    state = (
        1 - lane,
        tuple(h),
        tuple(q),
        (i + len(w[0])) % 12,
        (j + len(w[1])) % 12,
        label,
        count,
    )
    return state, w, deliver


def grant(key, v, a):
    lane, h, q, i, j, label, count = key
    stock = list(q)
    stock[v] += 1
    return (lane, h, tuple(stock), i, j, "".join(sorted(label + a)), count)


def census(h0, slots):
    queue = deque()
    for word in R["SETS"]:
        h, _, _ = X["RUN"](D, slots, h0, [34 if a == "A" else 37 for a in word])
        for lane in range(2):
            queue.append((lane, tuple(h), (0,) * 38, 0, 0, "".join(sorted(word)), 0))
    graph = {}
    while queue:
        key = queue.popleft()
        if key in graph:
            continue
        graph[key] = step(key)
        queue.append(graph[key][0])
        if len(key[-2]) < 2:
            queue.extend([grant(key, 34, "A"), grant(key, 37, "B")])
    return graph


def check_cycle(graph, cycle, saving):
    assert len(cycle) == 14 and all(t[-1] == 2 for t in cycle)
    total = [sum(graph[t][2][v] for t in cycle) for v in range(39)]
    assert sum(total) == 420 and total[:2] == [15, 15] and total[38] == 12, total
    assert total[34] == total[37] == 6
    start = cycle[0]
    label = start[-2]
    target = (PAID[saving[label]], "SDS" if label == "BB" else "DDS")
    for k, code in enumerate(target):
        word = "".join(graph[t][1][k] for t in cycle)
        j = start[3 + k]
        assert len(word) == 12
        assert word[-j:] + word[:-j] == code.replace("D", "++--").replace("S", "+-+-")
        assert all(word != word[d:] + word[:d] for d in range(1, 12))


def verify():
    _, _, cold, _ = R["archive"]()[0]
    slots, h, _ = X["initial"](1744, False, cold)
    saving = R["prices"](h, slots)
    end, _, b = X["replay"](h, slots, [0, 1] * 6)
    assert (
        end == h and sum(op < 251 for s in b.values() for op in bytes.fromhex(s)) == 420
    )
    graph = census(h, slots)
    rank = {}
    cycles = Counter()
    for key in graph:
        path = []
        pos = {}
        while key not in rank and key not in pos:
            pos[key] = len(path)
            path.append(key)
            key = graph[key][0]
        if key in pos:
            cycle = path[pos[key] :]
            check_cycle(graph, cycle, saving)
            cycles[key[-2]] += 1
            rank.update(dict.fromkeys(cycle, 0))
        for k in reversed(path):
            if k not in rank:
                rank[k] = rank[graph[k][0]] + 1
    bounds = {
        name: max(d for key, d in rank.items() if key[-2] == name) for name in cycles
    }
    print(len(graph), dict(cycles), bounds)
    assert (
        len(rank) == len(graph) == 4363
        and sum(cycles.values()) == 7
        and cycles["BB"] == 2
    )
    assert bounds == {"": 62, "A": 63, "B": 56, "AB": 77, "AA": 77, "BB": 61}
    return bounds


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    verify()
