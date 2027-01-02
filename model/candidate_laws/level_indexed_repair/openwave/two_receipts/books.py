"""Certify the single releases after erasing the visit logs and first lanes."""

from argparse import ArgumentParser
from collections import Counter, defaultdict, deque
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE / "read.py"))
pack = R["P"]["packed"]
SITES = range(38)


def export():
    chart = R["read"](R["HELD"] / "calibration.json.gz", R["BASE"], True)
    trials = R["read"](HERE / "calibration.json.gz", R["CAL"])
    return {
        "near": chart["near"],
        "order": chart["priority"],
        "start": [
            next(
                r["books"]
                for r in chart["openings"]
                if r["seed"] == 5007 and r["reverse"] == f
            )
            for f in (0, 1)
        ],
        "batches": [[s, f, g, b, w] for s, f, g, _, b, _, w in trials],
    }


def inputs(near, order, row):
    """Inputs at word boundaries. Some are inside a batch and never queried."""
    seed, _, grants, books, new = row
    assert seed != 5007 and len(set(grants)) == len(grants) in (18, 19)
    assert all(u in SITES and u % 2 == grants[0] % 2 for u in grants)
    hands, words, prior = R["init"](near, order, books)
    keys = []
    tape = []
    for u, raw in enumerate(new):
        seq = bytes.fromhex(raw)
        assert all(248 <= x <= 253 for x in seq)
        w = [x % 8 for x in seq]
        tape.append(w)
        x = 1 + int(u in grants)
        d = hands[u]
        a, b = (j % 8 for j in words[u][-2:])
        h, i = prior[u][-2:]
        line = [(u, x, d, a, b, h, i)]
        for z in w:
            if z < 3:
                assert x > 0 and z == d
                d = (d + 1) % 3
                x -= 1
            else:
                h, i = i, z
                x += 1
            a, b = b, z
            line.append((u, x, d, a, b, h, i))
        assert x == 1
        keys.append(line)
    assert len(keys) == 38
    return grants, tape, keys


def isolated(tape, keys):
    """One debit, bounded on each side by a receipt or a book boundary."""
    for w, line in zip(tape, keys, strict=True):
        for j, z in enumerate(w):
            if (
                z < 3
                and (not j or w[j - 1] >= 3)
                and (j + 1 == len(w) or w[j + 1] >= 3)
            ):
                assert line[j][1] == 2
                yield line[j]


def events(near, order, tape):
    """A working payment has one event number at its two endpoints."""
    mail = defaultdict(deque)
    ids = [[0] * len(w) for w in tape]
    count = 1
    for u, w in enumerate(tape):
        for j, d in enumerate(w):
            if d >= 3:
                continue
            ids[u][j] = count
            v = near[u][d]
            if v < 38:
                mail[u, v].append(count)
            count += 1
    for v, w in enumerate(tape):
        for j, d in enumerate(w):
            if d >= 3:
                ids[v][j] = mail[order[v][d - 3], v].popleft()
    assert not any(mail.values())
    return ids, count


def constraints(near, order, paid, grants, tape, keys):
    """An edge a,b,n says rank(b) >= rank(a)+n on every compatible grouping."""
    ids, count = events(near, order, tape)
    graph = [[] for _ in range(count)]

    def edge(a, b, n):
        graph[a].append((b, n))

    def exact(a, b, n):
        edge(a, b, n)
        edge(b, a, -n)

    lane = grants[0] % 2
    for u, w in enumerate(tape):
        for j, d in enumerate(w):
            b = ids[u][j]
            if d < 3:
                edge(0, b, (u - lane) % 2)
            if not j:
                if d < 3:
                    assert u in grants
                    exact(0, b, 0)
                continue
            a = ids[u][j - 1]
            e = w[j - 1]
            if e >= 3 and d >= 3:
                edge(a, b, 0 if e < d else 2)
                if keys[u][j] in paid:
                    edge(b, a, 0)
            elif e >= 3:
                exact(a, b, 1)
            elif d >= 3:
                edge(a, b, 1)
            else:
                edge(a, b, 0)
                edge(b, a, -2)
                if j >= 3 and max(w[j - 3 : j]) < 3:
                    edge(ids[u][j - 3], b, 2)
    return ids, graph


def paths(graph):
    """Find lower bounds from the first funded lane and paths attaining them."""
    lo = [-1] * len(graph)
    lo[0] = 0
    queue = deque([0])
    pending = {0}
    while queue:
        a = queue.popleft()
        pending.remove(a)
        for b, n in graph[a]:
            if lo[b] < lo[a] + n:
                lo[b] = lo[a] + n
                assert lo[b] < 2 * len(graph)
                if b not in pending:
                    queue.append(b)
                    pending.add(b)
    assert lo[0] == 0 and min(lo) >= 0
    tight = [
        [b for b, n in edges if lo[b] == lo[a] + n] for a, edges in enumerate(graph)
    ]
    return lo, tight


def reaches(edges, a, b):
    stack = [a]
    seen = {a}
    while stack:
        for v in edges[stack.pop()]:
            if v == b:
                return True
            if v not in seen:
                stack.append(v)
                seen.add(v)
    return False


def silences(near, order, paid, trial):
    grants, tape, keys = trial
    ids, graph = constraints(near, order, paid, *trial)
    lo, tight = paths(graph)
    for u, w in enumerate(tape):
        yield keys[u][-1]
        for j, z in enumerate(w):
            k = keys[u][j]
            if k[1] != 1 or z < 3:
                continue
            b = ids[u][j]
            if not j:
                if lo[b] > (u - grants[0]) % 2:
                    yield k
            else:
                assert w[j - 1] < 3
                a = ids[u][j - 1]
                if lo[b] - lo[a] >= 3 and reaches(tight, a, b):
                    yield k


def ninth(near, order, paid, rows, trials):
    """A path through workers 1 and 9 forces a visit that rank order alone misses."""

    def find(seed):
        (trial,) = [r for row, r in zip(rows, trials, strict=True) if row[0] == seed]
        return trial

    trial = find(5415)
    _, tape, keys = trial
    k = keys[9][10]
    assert k == (9, 1, 1, 5, 0, 5, 5)
    assert tape[9][9:12] == [0, 3, 4]
    (before,) = [row[3][9] for row in rows if row[0] == 5415]
    assert (
        sum(x % 8 >= 3 for x in bytes.fromhex(before))
        + sum(x >= 3 for x in tape[9][:10])
        == 95
    )
    for u, j, seed, m in [(1, 13, 5123, 18), (9, 11, 5098, 32)]:
        _, other, contexts = find(seed)
        assert tape[u][j - 1 : j + 1] == [3, 4]
        assert keys[u][j] == contexts[u][m] and keys[u][j] in paid
        assert other[u][m - 1] >= 3 and other[u][m] < 3 and other[u][m + 1] >= 3

    ids, g = constraints(near, order, set(), *trial)
    a, b = ids[9][9:11]
    # Require a gap of at most one in the weaker graph.
    g[b].append((a, -1))
    weak, _ = paths(g)
    assert weak[b] - weak[a] == 1
    ids, g = constraints(near, order, paid, *trial)
    chain = [
        (9, 10),
        (4, 13),
        (1, 13),
        (10, 12),
        (19, 10),
        (19, 11),
        (19, 12),
        (16, 11),
        (27, 8),
        (27, 9),
        (24, 8),
        (9, 12),
        (9, 11),
    ]
    ranks = [ids[u][j - 1] for u, j in chain]
    assert (ranks[0], ranks[-1]) == (a, b)
    costs = [1, 0, -1, 0, 1, 1, 1, 1, 1, -1, -1, 0]
    assert sum(costs) == 3
    for x, y, c in zip(ranks[:-1], ranks[1:], costs, strict=True):
        assert (y, c) in g[x]
    return k


def decision(near, order, before, track, k):
    """The first sixteen transfers after a grant at 1 reach this quiet input."""
    live = R["init"](near, order, before)
    stock = [1 + int(u == 1) for u in SITES]
    for u, v in zip(track[:16], track[1:17], strict=True):
        sent = set()
        assert R["issue"](near, live, stock, sent, u, 1)[0][1] == v
        R["receive"](near, order, live, stock, sent)
    assert track[16] == 1 and stock[1] == 2 and len(live[2][9]) == 94
    assert R["key"](9, stock, live) == k and near[9][k[2]] == 24
    print("After 16 transfers worker 1 pays and 9 keeps its unit at receipt 94.")


def controls():
    for name, credit, payers in [
        ("challenge", 93, [4, 4, 3]),
        ("extra", 105, [4, 4, 5]),
    ]:
        (row,) = json.loads(decompress((HERE / (name + ".json.gz")).read_bytes()))
        seed, f, g, _, before, _, new = row
        assert (seed, f) == (5258 if name == "challenge" else 5129, 0)
        word = [z % 8 for z in bytes.fromhex(before[19])]
        w = [z % 8 for z in bytes.fromhex(new[19])]
        incoming = [x for x in word if x >= 3]
        (j,) = [
            j
            for j, x in enumerate(w)
            if x >= 3 and len(incoming) + sum(y >= 3 for y in w[: j + 1]) == credit
        ]
        assert (incoming + [z for z in w[: j + 1] if z >= 3])[-3:] == payers
        assert 1 + int(19 in g) + sum(1 if z >= 3 else -1 for z in w[: j + 1]) == 2
        assert w[j - 1] == 2 and w[j + 1] == 0 and w[j + 2] >= 3
        print("At", seed, "the single debit at 19 follows receipt", credit)


def forecast(data):
    near = data["near"]
    result = []
    for f in (0, 1):
        order = data["order"][f]
        before = data["start"][f]
        rows = [row for row in data["batches"] if row[1] == f]
        trials = [inputs(near, order, row) for row in rows]
        assert len(trials) == (26, 29)[f]
        paid = {k for _, t, w in trials for k in isolated(t, w)}
        zero = {k for r in trials for k in silences(near, order, paid, r)}
        assert all(k[1] == 1 for k in zero)
        if f:
            critical = ninth(near, order, paid, rows, trials)
            assert critical in zero
        table = {k: () for k in zero}
        for k in paid:
            u, _, d, *_ = k
            table[k] = ((d, near[u][d]),)
        seen = set()
        for u in SITES:
            plans = {}
            for lane in (0, 1):
                track, cuts, books = R["route"](
                    near, order, before, table, set(), u, lane, seen, {}
                )
                plans[lane] = cuts
                if not lane:
                    result.append([before, books, track, plans])
                else:
                    assert result[-1][1:3] == [books, track]
            if f and u == 1:
                decision(near, order, before, track, critical)
        print(
            "priority",
            f,
            len(paid),
            len(zero),
            len(seen),
            Counter(k[1] for k in seen),
            flush=True,
        )
        assert len(seen) == (505, 507)[f]
    return pack(result)


def check():
    data = export()
    print("Projection", len(pack(data)), sha256(pack(data)).hexdigest())
    assert (
        sha256(pack(data)).hexdigest()
        == "39090d866072e637f0b35cbd7f46ae8dffe211f0790c0c8125b077685d17f015"
    )
    controls()
    output = forecast(data)
    print("Forecast", len(output), sha256(output).hexdigest())
    assert (
        sha256(output).hexdigest()
        == "80904663826315bd6417ea248d8a73344c363e99ff76e78ca5caba91f9325533"
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    parser = ArgumentParser()
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--export", type=Path)
    mode.add_argument("--predict", type=Path)
    args = parser.parse_args()
    if args.export:
        with args.export.open("xb") as stream:
            stream.write(pack(export()))
    elif args.predict:
        print(sha256(forecast(json.loads(args.predict.read_bytes()))).hexdigest())
    else:
        check()
