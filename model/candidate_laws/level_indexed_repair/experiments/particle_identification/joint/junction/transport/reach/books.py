"""Audit movement and the claims of the local observers from their paid books."""

from collections import Counter, deque
import gzip
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parent)]
from all_lengths import CHARGE, calibration, contacts, working  # noqa: E402
from guides import guides, next_after, targets  # noqa: E402


def book(file):
    return json.loads(gzip.decompress(file.read_bytes()))


Q, B = calibration["calibrate"](book(CHARGE / "books.json.gz"))


def audit(row, roster, stock, ready, baseline, sign):
    """Match both local words. Only the two-grant relay control pays twice at once."""
    stock = Counter(stock)
    stock.update(row["grants"])
    words = {int(k): deque(bytes.fromhex(raw)) for k, raw in row["books"].items()}
    assert all(words.values())
    door = {u: contacts(u).index(v) for u, v in ready.items()}
    credits = Counter()
    ledger = Counter({u: Q.get(u, 0) * n for u, n in stock.items()})
    for u, (n, h) in baseline.items():
        ledger[u] += (B[u][door[u]] - B[u][h] if u in B else 0) - n * Q.get(u, 0)

    def changes():
        # Check the contact ledger by recomputing stock and hand differences.
        values = {}
        for u in set(stock) | set(baseline):
            n, h = baseline.get(u, (0, 0))
            value = (stock[u] - n) * Q.get(u, 0)
            if u in B:
                value += B[u][door.get(u, 0)] - B[u][h]
            if value % 3:
                values[u] = value % 3
        assert values == {u: value % 3 for u, value in ledger.items() if value % 3}
        return values

    events, joint = [], []
    while True:
        active = [u for u, n in stock.items() if n > 1]
        local = changes()
        if not active:
            break
        u, = active
        if stock[u] == 2 and local == {u: sign}:
            joint.append((u, credits[u]))
        for _ in range(stock[u] - 1):
            side = words[u].popleft()
            assert side == door[u]
            door[u] = (side + 1) % 3
            v = contacts(u)[side]
            stock[u] -= 1
            if working(v):
                slot = roster[str(v)][1].index(u)
                assert words[v].popleft() == 3 + slot
                stock[v] += 1
                credits[v] += 1
            events.append((u, v, credits[u]))
            ledger[u] -= Q.get(v, 0)
            ledger[v] += Q.get(v, 0)
    assert not any(words.values())
    return events, joint, local


def check_rosters(data):
    assert len(data["rosters"]) == 2
    for priority, roster in enumerate(data["rosters"]):
        for u, (chart, incoming) in roster.items():
            assert tuple(chart) == contacts(int(u))
            assert incoming == sorted((v for v in chart if working(v)), reverse=bool(priority))


def launches():
    data = book(HERE / "books.json.gz")
    check_rosters(data)
    cases = data["cases"]
    seen = set()
    edges = set()
    for priority, roster in enumerate(data["rosters"]):
        for s, t, path in guides(Q, contacts, working):
            j = path[-1]
            m = Q[t]
            ready = targets(t, path, contacts, working)
            direct = next_after(j, s, contacts) == t
            witness = ready[t]
            assert witness not in path

            def trial(setting, grants):
                key = f"{priority}/{s}/{t}/{setting}"
                assert key not in seen
                seen.add(key)
                row = cases[key]
                assert row["grants"] == grants
                stock = set(ready) - {s}
                if setting == "gap":
                    stock.remove(path[-2])
                base = {u: (int(u in stock), contacts(u).index(v)) for u, v in ready.items()}
                return row["books"], audit(row, roster, stock, ready, base, m)

            assert trial("single", [s]) == ({}, ([], [], {s: Q[s]}))
            books, (events, joint, final) = trial("full", [s, s])
            route = [s, j, *path] if ready[s] == j else [*path, s, j]
            assert [(u, v) for u, v, _ in events[:len(route)-1]] == list(zip(route, route[1:]))
            first = [(s, 0), (j, 2)]
            edges.add((m, s, j))
            if not direct:
                assert joint == first
                continue
            assert joint == first + [(t, 1)]
            assert final == {t: m}
            assert events[len(route)-1:] == [(j, t, 2), (t, witness, 1)]
            edges.add((m, s, t))
            gap, _ = trial("gap", [s, s])
            assert str(t) not in gap
            relay, (events, joint, final) = trial("relay", [j, j])
            assert not joint and final == {s: Q[s], t: m}
            assert events == [(j, s, 0), (j, t, 0), (t, witness, 1)]
            for u in (t, witness):
                assert books[str(u)] == relay[str(u)]
    assert seen == cases.keys() and len(seen) == 396 and len(edges) == 99
    return edges


def one_contact():
    data = book(HERE / "direct.json.gz")
    check_rosters(data)
    cases = data["cases"]
    edges = set()
    for priority, roster in enumerate(data["rosters"]):
        for t in Q:
            for j in contacts(t):
                if not working(j):
                    continue
                full, control = cases[f"{priority}/{j}/{t}"]
                assert control == {"grants": [j], "books": {}}
                assert full["grants"] == [j]
                witness = next(v for v in contacts(t) if v != j and working(v))
                base = {j: (1, (contacts(j).index(t) + 1) % 3), t: (1, contacts(t).index(witness))}
                events, joint, final = audit(full, roster, [j, t], {j: t, t: witness}, base, Q[t])
                assert events == [(j, t, 0), (t, witness, 1)]
                assert joint == [(j, 0), (t, 1)] and final == {t: Q[t]}
                edges.add((Q[t], j, t))
    assert len(cases) == 210 and len(edges) == 105
    return edges


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(len(launches() | one_contact()), "distinct signed transfers witnessed")
