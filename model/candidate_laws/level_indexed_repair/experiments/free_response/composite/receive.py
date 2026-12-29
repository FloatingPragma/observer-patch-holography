"""Audit paid books independently of service.c. Only forecast sees the science inputs."""

from collections import Counter, defaultdict
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
arms = runpy.run_path(str(HERE / "arms.py"))
write = runpy.run_path(str(HERE.parent / "decode.py"))["write"]
ROLES = arms["ROLES"]


def forecast(mask, stamp):
    """First arm's incoming ink and second arm's retained W,U page."""
    if mask == 15:
        return 1
    if stamp == ("W", 1):
        return 2 if mask else 0
    if not mask:
        return 2 if stamp in (("X", 1), ("U", 2)) else 1
    return 0


def receipt(i, books, pages, names):
    words = books[i]
    assert 3 <= words[0] % 8 <= 5 and all(b % 8 < 3 for b in words[1:])
    marks = tuple(sorted((int(key), (names[author], credit))
                         for key, (author, credit) in pages[str(i)].items()))
    return words[0] // 8, marks


def transfers(doors, edges, far, priority, batches, budget):
    """Predict all bilateral entries from the preset opening and the grants."""
    stock = {u: 1 for u in edges}
    stock.update(dict.fromkeys(far, 0))
    hand = {u: doors[u].index(v) for u, v in edges.items()}
    for batch in batches:
        active = set(batch)
        for u in batch:
            stock[u] += 1
        lane = 0  # After clearance the only new payer in a serial exposure is alone.
        while active:
            incoming = defaultdict(list)
            for u in tuple(active):
                if u % 2 != lane:
                    continue
                active.remove(u)
                assert 1 < stock[u] <= 3
                while stock[u] > 1:
                    k = hand[u]
                    v = doors[u][k]
                    assert v in stock
                    incoming[v].append((u, k))
                    stock[u] -= 1
                    hand[u] = (k + 1) % 3
            for v, senders in incoming.items():
                for u, k in sorted(senders, reverse=bool(priority)):
                    budget -= 2
                    assert budget >= 0
                    yield u, v, k
                    stock[v] += 1
                    if stock[v] > 1:
                        active.add(v)
            lane ^= 1
    assert budget == 0 and set(stock.values()) == {1}


def audit(books, pages, group, near, far, slots, trace, ink):
    """The audit can see both sides. The observer forecast never sees this trace."""
    assert set(pages) == set(map(str, near + far))
    memory = {u: (bit, ()) for u, bit in ink.items()}
    check, credits = defaultdict(bytearray), Counter()
    for u, v, k in trace:
        assert v not in group or u in group
        packet = memory.get(u, (0, ()))
        check[u].append(8 * packet[0] + k)
        check[v].append(8 * packet[0] + 3 + slots[v].index(u))
        credits[v] += 1
        memory[v] = write(memory.get(v, (0, ())), packet, v, credits[v])
    assert check == books
    for v in near + far:
        assert credits[v] == 1
        expected = {str(b): list(page) for b, page in memory[v][1]}
        assert pages[str(v)] == expected


def capture(group, q, contacts, working, radius, priority, rows):
    edges, near, far = arms["wiring"](group, contacts, working, radius)
    assert len(set(near + far)) == 4
    doors = {i: contacts(i) for i in set(edges) | set(far)}
    slots = {i: sorted(filter(working, d), reverse=bool(priority)) for i, d in doors.items()}
    role = dict(zip(group, ROLES, strict=True))
    donor = {v: k for k, v in role.items()}
    ink = {donor[v]: 1 << j for j, v in enumerate("WUVY")}
    unit = q[donor["X"]]
    assert unit in (1, 2)
    assert {v: q[i] for i, v in role.items() if q.get(i)} == {"W": 3 - unit, "X": unit}
    for (mode, site), (raw, pages) in zip(arms["trials"](), rows, strict=True):
        books = {int(i): bytes.fromhex(words) for i, words in raw.items()}
        result = []
        for pair in (near, far):
            names = {**role, **dict.fromkeys(pair, "T")}
            result.append(tuple(receipt(v, books, pages, names) for v in pair))
        assert result[0] == result[1]
        answer = forecast(result[0][0][0], dict(result[0][1][1]).get(3))

        inputs = [donor[v] for v in site]
        batches = [[v] for v in inputs] if mode == "serial" else [inputs]
        trace = list(transfers(doors, edges, far, priority, batches, sum(map(len, books.values()))))
        audit(books, pages, group, near, far, slots, trace, {} if mode == "blank" else ink)
        if mode == "pair":
            control = {i: bytes(b % 8 for b in row) for i, row in books.items()}
        if mode == "blank":
            assert books == control and result[0] == ((0, ()), (0, ()))
        target = sum(q.get(i, 0) for i in inputs) * unit % 3
        core = tuple((role[i], role.get(j, "K" if role[i] == "X" else "L"))
                     for i, j, _ in trace if i in role)
        yield mode, site, target, answer, result[0], core


def flights():
    data = arms["lab"]["book"](HERE / "forward.json.gz")
    for level, group, q, contacts, working in arms["layouts"]():
        for radius in arms["radii"](level):
            for p in (0, 1):
                key = f"{level}/{group[0]}/{radius}/{p}"
                yield capture(group, q, contacts, working, radius, p, data.pop(key))
    assert not data


def verify():
    counts = Counter()
    for batch in flights():
        errors = set()
        observed = {}
        for mode, site, target, answer, record, _ in batch:
            if mode == "pair":
                assert answer == target
            if mode == "serial" and answer != target:
                errors.add(site)
            counts[mode] += 1
            observed[mode, site] = record
        assert errors == set("WW WX UX VW VX ZX AX BX CX NX YX".split())
        counts["misses"] += len(errors)
        assert observed["serial", "VU"] == observed["serial", "VW"]
        for a, b, field in [("WZ", "ZZ", 1), ("WX", "UX", 0)]:
            x, y = (observed["pair", t] for t in (a, b))
            assert x[0] == y[0] and x[1][0] == y[1][0]
            m, n = (dict(t[1][1])[3] for t in (x, y))
            assert m[field] != n[field] and m[1 - field] == n[1 - field]
    return dict(counts)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(verify())
