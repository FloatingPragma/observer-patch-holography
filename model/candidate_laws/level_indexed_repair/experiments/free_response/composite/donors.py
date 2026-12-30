"""What can identify the funding if a neighbouring door may also change?"""

from collections import Counter
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
lab = runpy.run_path(str(HERE / "receive.py"))
arms = lab["arms"]


def check(level, group, q, contacts, working, radius, priority, rows):
    edges, near, far = arms["wiring"](group, contacts, working, radius, True)
    doors = {i: contacts(i) for i in set(edges) | set(far)}
    slots = {i: sorted(filter(working, d), reverse=bool(priority)) for i, d in doors.items()}
    donors = dict(zip(lab["ROLES"], group, strict=True))
    w, x = donors["W"], donors["X"]
    assert q[w] + q[x] == 3
    rows = iter(rows)
    counts = Counter()
    for arm, marks, trials in arms["donor_cases"](level, radius, priority):
        source = donors[arm]
        opening = edges.copy()
        turn_price = 0
        if arm != "W":
            assert not q.get(source, 0)
            opening[source] = w
            k = doors[source].index(w)
            assert doors[source][(k + 1) % 3] == edges[source]
            # One payment through W restores the original first door.
            turn_price = q[w] - q.get(source, 0)
            if level == 202:
                offset = arms["lab"]["OFFSETS"].get(source, (0, 0, 0))
                assert (offset[k] - offset[(k + 1) % 3]) % 3 == turn_price
        ink = {donors[label]: 1 << j for j, label in enumerate(marks)}
        for gap, site in trials:
            inputs = [donors[u] for u in site]
            stock_price = sum(q.get(i, 0) for i in inputs) * q[x] % 3
            assert stock_price == (1 if arm == "W" else 2)
            assert (stock_price + turn_price * q[x]) % 3 == 1
            raw, pages = next(rows)
            books = {int(i): bytes.fromhex(row) for i, row in raw.items()}
            trace = list(lab["transfers"](doors, opening, far, priority, inputs, gap,
                                          sum(map(len, books.values()))))
            lab["audit"](books, pages, group, near, far, slots, trace, ink)
            records = {u: (books[u], pages[str(u)]) for u in near + far}
            moves = Counter((u, v) for u, v, _, _ in trace)
            if arm == "W":
                control = books, records, moves, trace
                continue
            assert moves == control[2] + Counter({(source, w): 1})
            if gap:
                assert trace[0][:2] == (source, w)
                # Disjoint recipients in one half-service have no mutual order.
                replay = Counter((u, v, k, t - 2) for u, v, k, t in trace[1:])
                assert replay == Counter(control[3])
            if len(trials) == 2:
                assert marks == "WUXCY"
                assert {i for i in set(books) | set(control[0])
                        if books.get(i) != control[0].get(i)} == {w, source}
                assert records == control[1]
                counts["prepared"] += 1
            else:
                different = arm == "Z" and "Z" in marks
                for pair in near, far:
                    assert any(records[i] != control[1][i] for i in pair) == different
                counts[arm, different] += 1
    assert next(rows, None) is None
    return counts


def verify():
    data = arms["lab"]["book"](HERE / "donors.json.gz")
    counts = Counter()
    for level, group, q, contacts, working in arms["layouts"]():
        for radius in arms["radii"](level):
            for priority in (0, 1):
                key = f"{level}/{group[0]}/{radius}/{priority}"
                counts.update(check(level, group, q, contacts, working, radius, priority,
                                    data.pop(key)))
    assert not data
    return dict(counts)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(verify())
