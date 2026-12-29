"""Small-sphere transfer. Default replay uses only the contact rule and paid books."""

from ast import Assign, literal_eval, parse
from collections import Counter
import gzip
import json
from pathlib import Path
import runpy
import sys

HERE = Path(__file__).resolve().parent
LAW = HERE.parents[2]
survey = runpy.run_path(str(HERE / "prices.py"))["survey"]


def geometry(level):
    # Rebuild the contacts from oriented triangles, independent of NumPy.
    module = parse((LAW / "screen.py").read_text(encoding="utf-8"))
    faces, = [literal_eval(n.value) for n in module.body if isinstance(n, Assign)
              and getattr(n.targets[0], "id", None) == "FACES"]
    for _ in range(level):
        edges, children = {}, []

        def midpoint(i, j):
            return edges.setdefault(tuple(sorted((i, j))), len(edges))

        base = 1 + max(max(face) for face in faces)
        for a, b, c in faces:
            x, y, z = (base + midpoint(i, j) for i, j in ((a, b), (b, c), (c, a)))
            children.extend(((a, x, z), (b, y, x), (c, z, y), (x, y, z)))
        faces = children
    owner = {(f[k], f[k-1]): i for i, f in enumerate(faces) for k in range(3)}
    assert len(owner) == 3 * len(faces) == 60 * 4**level
    # Placement 1 has no protected collector in this range. The native
    # opening check below compares every working side and every collector.
    drains = set(range(139, len(faces), 257)) or {len(faces) - 1}
    return {i: tuple(owner[f[k], f[(k+1) % 3]] for k in range(3))
            for i, f in enumerate(faces) if i not in drains}


def registers(group):
    return tuple(2*i + int(b) for i, b in zip(group, "0111001001", strict=True))


def contacts(doors, i):
    return tuple(2*j + 1 - i % 2 for j in doors[i//2])


def opening(doors, group):
    w, u, v, z, x, a, b, c, n, y = group
    exit_site, = set(contacts(doors, x)) - {u, y}
    edges = {w: u, u: w, v: a, z: n, a: b, b: c, c: u, n: y, y: x, x: exit_site}
    return {i: contacts(doors, i).index(j) for i, j in edges.items()}


def acquire(level, doors, selected):
    from dataclasses import replace
    import numpy as np
    sys.path.insert(0, str(LAW))
    from engine import Settlement, prepare

    cases = {}
    for priority in (0, 1):
        m = prepare(level, stock=1, reverse_priority=bool(priority))
        assert list(m.names) == list(range(20 * 4**level))
        assert set(np.flatnonzero(m.active[:-1])) == {2*i + b for i in doors for b in (0, 1)}
        for i in map(int, np.flatnonzero(m.active)):
            near = [j if j//2 in doors else m.sink for j in contacts(doors, i)]
            assert m.near[i].tolist() == near
        for kind, (homes, _) in selected.items():
            group = registers(homes)
            hand, stock = np.zeros_like(m.hand), np.zeros_like(m.stock)
            for i, k in opening(doors, group).items():
                stock[i], hand[i] = 1, k
            stock[group[0]] += 2
            bank = Settlement(replace(m, hand=hand, stock=stock,
                                      mask=np.zeros_like(m.mask), sources=[]))
            bank.advance(reverse=bool(priority))
            assert bank.settled and not bank.stock[m.sink]
            cases[f"{kind}/{priority}"] = {
                str(i): bank.words(i).tobytes().hex()
                for i in map(int, np.flatnonzero(bank.credit + bank.debit))
            }
    return cases


def transfer(doors, group, books, priority):
    w, u, v, z, x, a, b, c, n, y = group
    hands = opening(doors, group)
    paid, got = Counter(), Counter()
    held = Counter(group)
    held[w] += 2
    before = {}
    receipts = []
    for key, raw in books.items():
        i = int(key)
        near = contacts(doors, i)
        payers = sorted((j for j in near if j//2 in doors), reverse=bool(priority))
        words = bytes.fromhex(raw)
        if i == x:
            assert len(words) == 4 and min(words[:2]) >= 3 and max(words[2:]) < 3
        last = None
        for word in words:
            assert 0 <= word < 6
            if word < 3:
                assert held[i] > 1 and word == hands.get(i, 0)
                hands[i] = (word + 1) % 3
                held[i] -= 1
                paid[i, near[word]] += 1
                edge = i, near[word]
                event = edge, paid[edge]
            else:
                held[i] += 1
                edge = payers[word - 3], i
                got[edge] += 1
                event = edge, got[edge]
                if i == x:
                    receipts.append(event)
            before.setdefault(event, set())
            if last is not None:
                before[event].add(last)
            last = event
    assert paid == got and max(held.values()) == 1
    # Identify both ends by payer, recipient and occurrence. Close X's
    # two receipts under local predecessors before comparing with the plan.
    past = set(receipts)
    while True:
        larger = past.union(*(before[event] for event in past))
        if larger == past:
            break
        past = larger
    ready = set()
    while len(ready) < len(before):
        extra = {event for event, previous in before.items() if previous <= ready} - ready
        assert extra
        ready.update(extra)
    observed = Counter(edge for edge, occurrence in past)
    edges = [(w, u), (w, v), (u, w), (v, a), (w, z), (a, b),
             (z, n), (b, c), (n, y), (c, u), (y, x), (u, x)]
    assert observed == Counter(edges)
    return observed, paid


def inventory(tickets, q, group):
    def price(i):
        return 0 if i % 2 else q[i//2]

    ledger = Counter({group[0]: 2 * price(group[0])})
    for (i, j), count in tickets.items():
        ledger[i] -= count * price(j)
        ledger[j] += count * price(j)
    assert sum(ledger.values()) % 3 == 2
    return {i: v % 3 for i, v in ledger.items() if v % 3}


def main(native, record):
    path = HERE / "levels.json.gz"
    data = {} if native else json.loads(gzip.decompress(path.read_bytes()))
    for level in range(5):
        doors = geometry(level)
        size, counts, selected = survey(doors)
        name = str(level)
        if native:
            data[name] = acquire(level, doors, selected)
        zero = counts.pop("zero", 0)
        print(level, size, zero, sorted((k, f, v) for (k, f), v in counts.items()))
        assert set(data[name]) == {f"{kind}/{j}" for kind in selected for j in (0, 1)}
        for kind, (homes, options) in selected.items():
            group = registers(homes)
            target = {group[4]: 1, group[-1]: 1}
            for p in (0, 1):
                prefix, paid = transfer(doors, group, data[name][f"{kind}/{p}"], p)
                for key, q in options.items():
                    result = inventory(prefix, q, group)
                    assert (result == target) == (key == "fit")
                    if key == "fit":
                        assert inventory(paid, q, group) == target
                    if not p:
                        print(" ", kind, key, group[0], group[4], result, inventory(paid, q, group))
    if native:
        raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
        if record:
            with path.open("xb") as out:
                out.write(gzip.compress(raw, mtime=0))
        assert gzip.decompress(path.read_bytes()) == raw


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--native"], ["--record"]):
        raise SystemExit("Enable assertions. Use --native for a fresh run or --record once.")
    main(bool(sys.argv[1:]), sys.argv[1:] == ["--record"])
