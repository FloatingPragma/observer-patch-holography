"""Audit only bilateral books. No kernel, service cut, sender timestamp or NumPy."""

from collections import Counter, defaultdict
import gzip
from itertools import permutations, product
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from decode import (
    DONORS, FAR, GATES, JOINTS, RELAYS, TRAPS, WORDS, compile_tables, local_record,
)


def load(name):
    return json.loads(gzip.decompress((HERE / (name + ".json.gz")).read_bytes()))


def atlas(run):
    inverse = {v: int(k) for k, v in run["chart"].items()}
    assert len(inverse) == len(run["chart"])
    ports = {inverse[int(u)]: tuple(tuple(inverse.get(v) for v in group)
                                  for group in pairs)
             for u, pairs in run["ports"].items()}
    return inverse, ports


def normalize(row, inverse, ports):
    """Match issue and receipt by directed contact. No edge repeats here."""
    books, tickets = {}, [dict(), dict()]
    for name, (tape, pages) in row.items():
        u = inverse[int(name)]
        events = []
        for x in bytes.fromhex(tape):
            tag, op = divmod(x, 8)
            kind, k = divmod(op, 3)
            assert kind < 2
            v = ports[u][kind][k]
            t = (v, u) if kind else (u, v)
            assert v is not None and t not in tickets[kind]
            tickets[kind][t] = tag
            events.append(t)
        copies = {bits: (inverse[author], credit) for bits, author, credit in pages}
        assert len(copies) == len(pages)
        books[u] = (events, copies)
    assert tickets[0] == tickets[1]
    return books, tickets[0]


def verify(books, tickets, mode, end, *, pilot=False):
    """Reconstruct causal transfers in any ready order and branch at every pool."""
    opening = {"station": (2004, 1900, 1964, 2000, 1850),
               "source": (*DONORS, 2000, 1900), "blank": ()}[mode]
    tags = defaultdict(int, {u: 1 << k for k, u in enumerate(opening)})
    originals, dates = defaultdict(dict), Counter()
    # Each entry is one possible position per donor of its payable excess.
    states = {DONORS + (DONORS[:1] if pilot else ())}
    pending = {u: list(reversed(events)) for u, (events, _) in books.items()}
    for _ in tickets:
        t = next((q[-1] for u, q in pending.items() if q and q[-1][0] == u
                  and pending[q[-1][1]] and pending[q[-1][1]][-1] == q[-1]), None)
        assert t is not None, "cyclic or unmatched books"
        u, v = t
        assert pending[u].pop() == pending[v].pop() == t
        states = {s[:k] + (v,) + s[k + 1:] for s in states
                  for k, x in enumerate(s) if x == u}
        assert states and tickets[t] == tags[u]
        dates[v] += 1
        if tags[u] & ~tags[v]:
            tags[v] |= tags[u]
            if tags[v].bit_count() == 2:
                originals[v][tags[v]] = (v, dates[v])
        for pair, stamp in originals[u].items():
            originals[v].setdefault(pair, stamp)
    assert not any(pending.values())
    assert all(originals[u] == pages for u, (_, pages) in books.items())
    if pilot:
        # Two separately issued payments from 2014 terminate together.
        # The two issues need no intrinsic serial number on a work unit.
        assert all({s[0], s[3]} == {1837, 1838} and s[1:3] == FAR[1:] for s in states)
        return
    assert all(set(s) == set(end) for s in states)
    return frozenset(tuple(s.index(v) for v in end) for s in states)


def order(books):
    letters = []
    for i, u in enumerate(JOINTS):
        events, _ = books[u]
        assert len(events) == 4
        assert events[-1] == (u, GATES[i]) and (u, RELAYS[i]) in events
        assert {v for v, w in events if w == u} == {GATES[i], RELAYS[i - 1]}
        if events[1][1] == u:
            letters.append("X")
        else:
            letters.append("I" if events[0][0] == GATES[i] else "P")
    return tuple(letters)


def reception(row, inverse, readers):
    chart = {u: str(i) for i, u in inverse.items()}
    return tuple(local_record(row[chart[u]], inverse) for u in readers)


def mechanical(books):
    return {u: events for u, (events, _) in books.items()}


def clean_runs():
    data = load("books")
    assert set(data) == {s + "/" + r for s in ("3/0", "4/0", "202/0", "202/2105344")
                         for r in ("0", "1")}
    tables = {m: compile_tables(m)[0] for m in ("station", "source")}
    counts = Counter()
    for name, run in data.items():
        inverse, ports = atlas(run)
        assert len(inverse) == 57
        rows = run["experiments"]
        assert len(rows) == 12
        sources = defaultdict(set)
        for key, batch in rows.items():
            mode, switch, forward = key.split("/")
            turn, relay = int(switch), int(forward)
            end = FAR if relay else TRAPS
            ref = rows[f"blank/{turn}/{relay}"]
            seen = set()
            assert len(batch) == (13 if relay else 27) + 3 * name.startswith("202/0/")
            for label, row in batch.items():
                books, tickets = normalize(row, inverse, ports)
                if label == "empty":
                    assert not relay and set(tickets) == set(zip(TRAPS, FAR))
                    assert all(len(q) == 1 for q, _ in books.values())
                    counts["vacant"] += 1
                    continue
                if label.endswith("+"):
                    # Stop, pay locally, then compare every book with free passage.
                    assert not relay and row == rows[f"{mode}/{turn}/1"][label[:-1]]
                    old = normalize(batch[label[:-1]], inverse, ports)[0]
                    assert set(books) == set(old) | set(FAR)
                    for u, v in zip(TRAPS, FAR):
                        assert books[u][0] == old[u][0] + [(u, v)]
                        assert books[v][0] == [(u, v)]
                    counts["repurchase"] += 1
                    continue
                assert len(tickets) == 42 + 3 * relay
                baseline = normalize(ref[label], inverse, ports)[0]
                assert mechanical(books) == mechanical(baseline)
                true = verify(books, tickets, mode, end)
                word = order(books)
                assert word in WORDS
                if label.startswith("late"):
                    assert "X" in word and len(true) == 2
                    counts["late"] += 1
                    continue
                assert "X" not in word and len(true) == 1
                seen.add(word)
                counts["full"] += 1
                sources[mode, relay].update(true)
                if mode == "blank":
                    continue
                source = next(iter(true))
                for readers in [TRAPS, FAR] if relay else [TRAPS]:
                    readings = reception(row, inverse, readers)
                    answer = tuple(tables[mode][u][x] for u, x in zip(readers, readings))
                    if mode == "station":
                        assert answer == tuple((k + turn) % 3 for k in source)
                        twin = rows[f"station/{1-turn}/{relay}"][label]
                        twin_books = normalize(twin, inverse, ports)[0]
                        assert all(books[u] == twin_books[u] for u in readers)
                    else:
                        assert answer == source
                    counts[mode] += 3
            assert seen == {w for w in WORDS if "X" not in w}
        assert len(sources) == 6
        assert all(v == set(permutations(range(3))) for v in sources.values())
    return dict(counts)


def challenge():
    data = load("collisions")
    assert set(data) == {"0", "1"}
    counts = Counter()
    for switch in (0, 1):
        run = data[str(switch)]
        inverse, ports = atlas(run)
        assert all(u == i for i, u in inverse.items())
        p = ports[1960][1]
        assert (p.index(1873) < p.index(1967)) == bool(switch)
        decoders = {r: compile_tables("source", bool(switch), r == FAR)[1]
                    for r in (TRAPS, FAR)}
        for turn in (0, 1):
            trials = run["experiments"][str(turn)]
            assert set(trials) == {"".join(s) for s in product("0123", repeat=3) if "0" in s}
            seen = set()
            for label, row in trials.items():
                books, tickets = normalize(row, inverse, ports)
                assert len(tickets) == 45
                truth = verify(books, tickets, "source", FAR)
                word = order(books)
                seen.add(word)
                assert len(truth) == 2 ** word.count("X")
                other = data[str(1 - switch)]
                opposite = other["experiments"][str(turn)][label]
                panel = normalize(opposite, *atlas(other))[0]
                assert set(tickets) == {t for events, _ in panel.values() for t in events}
                assert order(panel) == word
                results = []
                for readers, table in decoders.items():
                    evidence = table[reception(row, inverse, readers)]
                    results.append(evidence)
                    assert (turn, word, truth) in evidence
                    if switch:
                        assert len(evidence) == 1
                    elif len(evidence) > 1:
                        assert {"".join(q) for _, q, _ in evidence} == {"IPI", "IPX"}
                assert results[0] == results[1]
                counts[switch, len(results[0])] += 1
            assert seen == set(WORDS)
    return dict(counts)


def path(books, departure):
    """Follow a named contact until the two routes meet."""
    route = [2014, departure]
    while route[-1] != 1837:
        u, v = route[-2:]
        events = books[v][0]
        k = events.index((u, v))
        assert k % 2 == 0 and events[k + 1][0] == v
        route.append(events[k + 1][1])
        assert len(route) <= 26
    return route


def races():
    data = load("races")
    local = compile_tables("source")[0]
    base = load("books")["202/0/0"]
    ref = normalize(base["experiments"]["source/0/1"]["0/12"], *atlas(base))
    counts = Counter()
    for rev in (0, 1):
        run = data[str(rev)]
        inverse, ports = atlas(run)
        assert ports[1837][1] == ((1848, 2002, 1838) if rev else (2002, 1848, 1838))
        exp = run["experiments"]
        assert len(exp) == 54
        assert normalize(exp["19/0/free"], inverse, ports) == ref
        for n, m in product((19, 21, 23), (0, 17, 19, 21, 23, 25)):
            free, immediate, delayed = (exp[f"{n}/{m}/{k}"]
                                        for k in ("free", "receipt", "clear"))
            assert free == immediate
            counts["identical"] += 1
            if not m:
                assert free == delayed
            for row, pause in ((free, False), (delayed, True)):
                books, tickets = normalize(row, inverse, ports)
                # Check that even a reader assuming uninterrupted funding could
                # pay for these books. The controller knows which history it bought.
                verify(books, tickets, "source", FAR, pilot=bool(m))
                incoming = reception(row, inverse, TRAPS)
                assert tuple(local[u][x] for u, x in zip(TRAPS, incoming)) == (0, 1, 2)
                signal = path(books, 2009)
                assert len(signal) == n + 1 and signal[-2] == 2002
                if m:
                    assert books[2014][0] == [(2014, 2013), (2014, 2009)]
                    pilot = path(books, 2013)
                    assert len(pilot) == m + 1 and pilot[-2] == 1848
                    assert set(pilot) & set(signal) == {2014, 1837}
                    earlier = books[1837][0][0][0] == 2002
                    assert earlier == (not pause and (n < m or n == m and not rev))
                    assert books[1837][1] == {9: (1837, 1 if earlier else 2)}
                    assert books[1838][1] == {9: (1838, 1)}
                    if not pause:
                        counts["shifted"] += int(free != delayed)
                        assert (free != delayed) == earlier
    return dict(counts)


def exclusions():
    """Negative controls on the archives. The timed response alone loses identity."""
    data = load("collisions")
    for switch in ("0", "1"):
        run = data[switch]
        inverse, ports = atlas(run)
        short = run["experiments"]["0"]["020"]
        pooled = run["experiments"]["0"]["022"]
        for row, w in [(short, "IPI"), (pooled, "IPX")]:
            assert order(normalize(row, inverse, ports)[0]) == tuple(w)
        for readers in (TRAPS, FAR):
            x, y = [reception(row, inverse, readers) for row in (short, pooled)]
            assert (x == y) == (switch == "0")
            assert tuple(t[0] for t in x) == tuple(t[0] for t in y)
    # A spurious original can keep a matching payment graph. The original
    # must also be recoverable from the causal order of earlier receipts.
    books, tags = normalize(pooled, inverse, ports)
    books[1962][1][9] = (1873, 1)
    try:
        verify(books, tags, "source", FAR)
    except AssertionError:
        return
    raise AssertionError("accepted a substituted writer")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    print(clean_runs())
    print(challenge())
    print(races())
    exclusions()
