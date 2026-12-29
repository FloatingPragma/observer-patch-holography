"""Audit only bilateral books. No kernel, service cut, sender timestamp or NumPy."""

from collections import Counter, defaultdict
import gzip
from itertools import product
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
    assert len(inverse) == len(run["chart"]) == 57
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


def verify(books, tickets, mode, end):
    """Reconstruct causal transfers in any ready order and branch at every pool."""
    opening = {"station": (2004, 1900, 1964, 2000, 1850),
               "source": (*DONORS, 2000, 1900), "blank": ()}[mode]
    tags = defaultdict(int, {u: 1 << k for k, u in enumerate(opening)})
    originals, dates = defaultdict(dict), Counter()
    # Each entry is one possible position per donor of its payable excess.
    states = {DONORS}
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
        rows = run["experiments"]
        assert len(rows) == 12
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
                if mode == "blank":
                    continue
                source = next(iter(true))
                for readers in [TRAPS, FAR] if relay else [TRAPS]:
                    readings = reception(row, inverse, readers)
                    answer = tuple(tables[mode][u][x] for u, x in zip(readers, readings))
                    if mode == "station":
                        assert answer == tuple((k + turn) % 3 for k in source)
                        twin = rows[f"station/{1-turn}/{relay}"][label]
                        for u in readers:
                            assert books[u] == normalize(twin, inverse, ports)[0][u]
                    else:
                        assert answer == source
                    counts[mode] += 3
            assert seen == {w for w in WORDS if "X" not in w}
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
                for readers, table in decoders.items():
                    evidence = table[reception(row, inverse, readers)]
                    assert (turn, word, truth) in evidence
                    if switch:
                        assert len(evidence) == 1
                    elif len(evidence) > 1:
                        assert {"".join(q) for _, q, _ in evidence} == {"IPI", "IPX"}
                counts[switch, len(evidence)] += 1
            assert seen == set(WORDS)
    return dict(counts)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    print(clean_runs())
    print(challenge())
