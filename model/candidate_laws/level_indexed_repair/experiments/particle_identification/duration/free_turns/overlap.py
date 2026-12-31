"""Crossing forecasts and a separate witness from matched tickets only."""

from collections import Counter, defaultdict, deque
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE / "read.py"))
SRC = run_path(str(HERE / "natural.py"))["SRC"]


def calibrate(row):
    """Orient the first exchange by each register's first entry, without lane numbers."""
    near, priority, sink = row["near"], row["priority"], row["sink"]
    incoming, repeats, first, second = {}, {}, {}, {}
    sources, targets = {}, {}
    for key, record in row["books"].items():
        u = int(key)
        tape = bytes.fromhex(record["prefix"])
        op = [v % 8 for v in tape]
        assert all(v < 6 for v in op)
        neighbours = set(near[u]) - {sink}
        if op[0] < 3:
            assert op[:3] == [(op[0]+j) % 3 for j in range(3)]
            k = 3
        else:
            k = 0
        q = op[k:k+len(neighbours)]
        assert q == sorted(q) and all(t >= 3 for t in q)
        assert {priority[u][t-3] for t in q} == neighbours
        for j, t in enumerate(q, k):
            targets[priority[u][t-3], u, 1] = tape[j] >> 3
        k += len(q)
        start = 0 if op[0] < 3 else k
        for j in range(start, start+3):
            v = near[u][op[j]]
            if v != sink:
                sources[u, v, 1] = tape[j] >> 3
        if op[0] < 3:
            # After the first three issues a station has one resident.
            assert op[k:k+len(q)] == op[:len(q)]
            incoming[u] = neighbours
            repeats[u] = {near[u][v] for v in op[:len(q)]} - {sink}
            for j in range(k, k+len(q)):
                v = near[u][op[j]]
                if v != sink:
                    sources[u, v, 2] = tape[j] >> 3
        else:
            assert op[k:k+3] == [(op[k]+j) % 3 for j in range(3)]
            first[u] = neighbours
            k += 3
            q = []
            while op[k] >= 3:
                targets[priority[u][op[k]-3], u, 2] = tape[k] >> 3
                q.append(op[k])
                k += 1
            assert q == sorted(set(q))
            second[u] = {priority[u][v-3] for v in q}
    assert sources == targets
    assert {(u, v) for u, adj in incoming.items() for v in adj} == {
        (u, v) for v, adj in first.items() for u in adj}
    assert {(u, v) for u, adj in repeats.items() for v in adj} == {
        (u, v) for v, adj in second.items() for u in adj}
    known = {min(incoming)}
    todo = list(known)
    while todo:
        for v in repeats[todo.pop()]:
            for u in second[v] - known:
                known.add(u)
                todo.append(u)
    return sum(map(len, incoming.values())), sum(map(len, second.values())), len(incoming)-len(known)


def forecast(near, sink, hands, start, dose, intake):
    """Expand only newly earned issues in the minimum-depth calculation."""
    assert 1 <= dose <= 3
    due = {start: dose}
    band = []
    position = hands.copy()
    reply = []
    while due:
        incoming = {}
        for u, count in due.items():
            assert 0 < count <= 3
            j = position[u]
            for _ in range(count):
                v = near[u][j]
                if u == start:
                    reply.append(j)
                if v == start:
                    band.append(3+intake.index(u))
                if v != sink:
                    incoming[v] = incoming.get(v, 0) + 1
                j = (j+1) % 3
            position[u] = j
        if band:
            reply.extend(sorted(band))
            band.clear()
        due = incoming
    return reply


def signed(row, sample):
    """Link one intake to the next by the two copies of each actual transfer."""
    root, dose, sink = sample["u"], row["dose"], row["sink"]
    incoming, outgoing = defaultdict(list), defaultdict(list)
    for k, raw in sample["books"].items():
        u = int(k)
        ops = bytes.fromhex(raw)
        j = i = 0
        while i < len(ops):
            v = (u, j)
            if j == 0 and u == root:
                credit = dose
            else:
                start = i
                while i < len(ops) and ops[i] % 8 >= 3:
                    op = ops[i]
                    assert op % 8 < 6
                    payer = row["priority"][u][op%8-3]
                    incoming[payer, u].append((v, op >> 3))
                    i += 1
                credit = i-start
            assert 0 < credit <= 3
            for _ in range(credit):
                op = ops[i]
                assert op % 8 < 3
                dest = row["near"][u][op%8]
                outgoing[u, dest].append((v, op >> 3))
                i += 1
            j += 1
    assert {e for e in outgoing if e[1] != sink} == set(incoming)
    adj = defaultdict(list)
    for e, entries in incoming.items():
        for (u, p), (v, q) in zip(outgoing[e], entries, strict=True):
            assert p == q
            adj[u].append(v)
    assert sum(len(a) for (u, v), a in outgoing.items() if v == sink) == dose
    dates = {(root, 0): 0}
    queue = deque(dates)
    while queue:
        u = queue.popleft()
        for v in adj[u]:
            if v not in dates:
                dates[v] = dates[u]+1
                queue.append(v)
            assert dates[v] == dates[u]+1
    assert all(v in dates for entries in incoming.values() for v, _ in entries)
    assert all(j == 0 or dates[u, j-1] < dates[u, j] for u, j in dates)
    return adj, dates


def path(adj, start, end):
    prev = {start: None}
    todo = deque([start])
    while todo:
        u = todo.popleft()
        for v in adj.get(u, []):
            if v not in prev:
                prev[v] = u
                todo.append(v)
    chain = [end]
    while chain[-1] != start:
        chain.append(prev[chain[-1]])
    return tuple(u for u, j in reversed(chain))


def stamps(row, words, u, v):
    """Receipt counts at a signed payment, in the two local books."""
    def marks(home, ticket):
        credit = 0
        for tag in bytes.fromhex(words[str(home)]):
            credit += tag % 8 >= 3
            if tag % 8 == ticket:
                yield credit
    source = marks(u, row["near"][u].index(v))
    target = marks(v, 3 + row["priority"][v].index(u))
    return list(zip(source, target, strict=True))


def witness(row, sample):
    root, words = sample["u"], sample["books"]
    assert row["books"][str(root)]["release"] == words[str(root)]
    adj, dates = signed(row, sample)
    if root != 163:
        return
    local = bytes.fromhex(words["163"])
    assert local == bytes.fromhex("f9faf8" + "fcf9fbfafdf8"*4 + "fcf9")
    # The first two pairs fix the affine conversion. All three later pairs pass.
    up = stamps(row, words, 184, 163)
    assert up[:2] == [(2, 1), (5, 4)] and len(up) == 5
    assert all(b == a-1 for a, b in up[2:])
    # Skip the initial three-way launch, then take the first three paired payments.
    down = stamps(row, words, 163, 166)
    assert down[1:4] == [(1, 4), (4, 5), (7, 7)]
    times = [dates[root, j] for j in (1, 4, 7, 10, 13)]
    assert times == [4, 14, 212, 688, 2196]
    short = path(adj, (root, 1), (root, 4))
    long = path(adj, (root, 10), (root, 13))
    assert short == (163, 166, 163, 228, 163, 184, 173, 184, 191, 184, 163)
    assert len(long) == 1509
    # The long walk contains every oriented contact of the short walk.
    # This is a multiset comparison. They need not occur consecutively.
    assert Counter(zip(short, short[1:])) < Counter(zip(long, long[1:]))
    print("163, inter-mark half returns", [b-a for a, b in zip(times, times[1:])])


def score(row, old, early):
    links, repeats, missing = calibrate(row)
    assert missing == 0
    assert row["dose"] == (2 if old else 3)
    if old:
        assert all(row[k] == old[k] for k in ("cuts", "near", "priority", "sink"))
    hands = {}
    for u, reading in row["books"].items():
        last = reading["last"]
        assert last % 8 < 3 and last >> 3 == 31
        hands[int(u)] = (last%8+1) % 3
    entries = receipts = 0
    for u in hands:
        proposed = forecast(row["near"], row["sink"], hands, u, row["dose"], row["priority"][u])
        release = row["books"][str(u)]["release"]
        if old:
            observed = (old["trials"][f"{u}/2"]["books"][str(u)] if early else
                        old["trials"][str(u)]["double"])
            assert observed == release
        assert bytes(op | (31 << 3) for op in proposed).hex() == release
        entries += len(proposed)
        receipts += sum(op >= 3 for op in proposed)
    print("Links, repeated, forks, entries, receipts", links, repeats, len(hands), entries, receipts)
    return entries


def main():
    data = R["load"]("opening.json.gz", "d5105954148679e253b4b402115bb87dab6ecf2361bbdc63f4fe1a76dbadbc9a")
    full = R["load"]("witness.json.gz", "a40092865ee9687ffea6311840c36d208c574660d9c3ba9a4e7ec7ef7c7491bb")
    old = R["load"](SRC / "spheres.json.gz",
                    "db4ffbecda99211f14b5af181bf21d672a7ec8127fc0c4199628e72ad56c22d6")
    fresh = R["load"]("transfer.json.gz", "08d415eb75146d204a45eedda1ecba7acc85a908fdb401a53d4e6e2c1ebbcb35")
    total = 0
    for name in ("0/1477", "1/1477", "2/1477", "2/2026", "2/4129"):
        level, seed = name.split("/")
        reference = old[level] if level != "2" else fresh.get(seed)
        total += score(data[name], reference, level != "2")
        witness(data[name], full[name])
    assert total == 39956


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
