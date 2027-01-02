"""Test the fixed 65 reading after a separate cleared payment."""

from collections import Counter, deque
from itertools import pairwise
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
B = run_path(str(HERE / "read.py"))
A = run_path(str(HERE / "follow.py"))
LABEL = A["LABEL"]
DIGEST = "0023dca44f801d38840bf2aab7af9f533796fc04a6a03c04fd24b0db992a8a09"


T = run_path(str(HERE / "timing.py"))
J = run_path(str(HERE / "joint.py"))
HOLD = "8eca41852647d5183630a40faffc5a02009cc4f293f5e9c1c63b41e1fd3cedac"


def contacts(pages, roster, root, sink):
    books = {int(k): deque(bytes.fromhex(s)) for k, s in pages.items()}
    path = [root]
    while books.get(path[-1]):
        u = path[-1]
        op = books[u].popleft()
        assert op < 3
        v = roster[u][0][op]
        path.append(v)
        if v == sink:
            break
        payment = books[v].popleft()
        assert 3 <= payment < 6 and roster[v][1][payment - 3] == u
    assert not any(books.values())
    return path


DOUBLE = "f6be08e205a8bb372a2149443c80490bf0965d7db8558ee5b1275f6e090f11e8"
REPORTS = "fca7bac2528abac0a2cac8c47d8d0bce483dfb37506e8625ab8a62245fffe5a5"
R = run_path(str(HERE / "reporters.py"))
SELECTED = frozenset(R["REPORTERS"])
QUIET = {"3", "8", "21", "65"}
NEXT = {54: 57, 55: 56, 56: 56}
EDGES = {
    54: ((21, 8, 3), (3, 10, 25, 42, 65)),
    55: ((3, 10, 23, 10, 25, 42, 65), (65, 40, 23, 38, 21)),
    56: ((65, 40, 23, 38, 21), (21, 8, 3)),
}
LONG10 = (3, 10, 23, 10, 25, 42, 65)
LONG23 = (65, 40, 23, 10, 23, 38, 21)


def dates(path):
    return sorted(j for v in B["indices"](path).values() for j in v[:3])


def native(archive, label, setup, u, books, path, initial):
    """Read only the six separately registered counters on the matching copies."""
    key = ",".join(map(str, (*setup, u)))
    starts, w, reports = archive[label].pop(key)
    assert books == w and len(reports) == len(R["PAIRS"])
    assert starts == [initial[h] for h in R["REPORTERS"]]
    indices = B["indices"](path)
    n = 0
    for (h, v), marks in zip(R["PAIRS"], reports, strict=True):
        # Opening credits can reach a reader late. Only count fresh credits.
        actual = [max(0, m - initial[h]) for m in marks]
        assert actual == [path[1:j].count(h) for j in indices[v]]
        n += len(marks)
    return n


def gaps(path, mark, forced):
    ids = dates(path)
    assert len(ids) == 9
    for a, b in pairwise(ids):
        other = set(path[a + 1 : b]) - set(B["READERS"])
        assert other & SELECTED
        if len(other) == 1:
            forced.update(other)
    result = []
    for k, (a, b) in enumerate(pairwise(ids[-3:])):
        leg = tuple(path[a : b + 1])
        assert (
            leg == EDGES[mark][k]
            or (mark == 54 and k == 1 and leg == LONG10)
            or (mark == 56 and k == 0 and leg == LONG23)
        )
        assert [h for h in leg[1:-1] if h in SELECTED] == [leg[-2]]
        result.append(leg)
    return tuple(result)


def cycle(panel):
    # Match the complete local paid prefix of the one reporter on each leg.
    # The same opening and all setup purchases are shared within this panel.
    local = {}
    tally = Counter()
    for u, (path, mark, legs) in panel.items():
        ends = dates(path)[-3:]
        for y, leg in zip(ends[1:], legs, strict=True):
            h = leg[-2]
            assert h != u
            before = tuple(
                (path[j - 1], path[j + 1]) for j in range(1, y) if path[j] == h
            )
            assert local.setdefault(h, before) == before
        tally[mark, legs] += 1
    assert set(local) == {8, 38, 42}
    assert tally == {
        (54, EDGES[54]): 9,
        (54, (EDGES[54][0], LONG10)): 6,
        (55, EDGES[55]): 1,
        (56, EDGES[56]): 1,
        (56, (LONG23, EDGES[56][1])): 16,
    }
    assert [panel[u][1] for u in (38, 8, 42)] == [54, 55, 56]
    assert panel[23][2] == EDGES[54] and panel[38][2][1] == LONG10
    assert panel[10][2] == EDGES[56] and panel[42][2][0] == LONG23


def controls():
    # A fixed directed flight price includes the departing and arriving port
    # contributions of separable handling. Endpoint contributions cancel.
    for short, long in [(EDGES[54][1], LONG10), (EDGES[56][0], LONG23)]:
        delta = Counter(pairwise(long))
        delta.subtract(pairwise(short))
        assert +delta == Counter({(10, 23): 1, (23, 10): 1}) and not -delta

        def cost(leg):
            turns = list(zip(leg, leg[1:], leg[2:]))
            return (
                len(leg) - 1 + 2 * sum(t in [(3, 10, 25), (40, 23, 38)] for t in turns)
            )

        assert cost(short) == cost(long) == 6


def check():
    controls()
    load = B["Z"]["load"]
    menu = load("rotation/launches.json.gz", B["BROAD"])
    source = B["F"]["PRIOR"]
    sources = source["load"]("books.json.gz", source["DIGEST"])
    prefix = load("gateway_prefix.json.gz", B["PREFIX"])
    more, rows = load("rotation/follow.json.gz", DIGEST)
    add, first, doubles = load("rotation/double.json.gz", DOUBLE)
    archive = load("rotation/reporters.json.gz", REPORTS)
    assert sum(map(len, archive.values())) == 69
    donors, pulses = A["menu"]()
    assert all(sorted(map(int, data)) == donors for data in [rows, doubles])
    assert first == rows["7"][0] and not first.keys() & QUIET
    positive = B["LABELS"][:2]
    assert archive.keys() == set(positive)
    count = Counter()
    records = {}
    training = set()
    seen = set()
    forced = set()
    paths = [set() for _ in range(3)]
    spans = [set() for _ in range(3)]
    baseline = {}
    for label in positive:
        base = menu[label]
        roster = {int(k): v for k, v in base[2].items()}
        sink = sources[label]["sink"]
        if label == LABEL:
            for table in [more, add]:
                for key, value in table.items():
                    assert roster.setdefault(int(key), value) == value
        start = Counter(
            {
                int(u): sum(op >= 3 for op in bytes.fromhex(s))
                for u, s in prefix[label].items()
            }
        )
        assert start[8] == 54 and [start[h] for h in B["READERS"]] == [37, 42, 94]
        setups = [((), [], {str(u): base[3][str(u)] for u in pulses})]
        if label == LABEL:
            for h in donors:
                w, shots = rows[str(h)]
                assert base[3][str(h)][0] == w and not w.keys() & QUIET
                setups.append(((h,), [w], shots))
                w, shots = doubles[str(h)]
                contacts(w, roster, h, sink)
                if w.keys() & QUIET:
                    assert not shots
                    count["skipped"] += 1
                else:
                    setups.append(((7, h), [first, w], shots))
        for setup, preparations, shots in sorted(setups, key=lambda x: len(x[0])):
            initial = start.copy()
            for h, words in zip(setup, preparations, strict=True):
                initial.update(contacts(words, roster, h, sink)[1:])
            assert initial[8] == 54
            k = len(setup)
            assert sorted(map(int, shots)) == pulses
            panel = {}
            for u in pulses:
                books, marks = shots[str(u)]
                path = contacts(books, roster, u, sink)
                if not setup or (setup == (7,) and u in B["ROOTS"]):
                    count["native"] += native(
                        archive, label, setup, u, books, path, initial
                    )
                assert B["score"](path, marks) == "correct"
                assert marks == [
                    54 + path[1:j].count(8) for j in B["indices"](path)[65]
                ]
                assert marks[1] == base[3][str(u)][1][1] and marks[2] == NEXT[marks[1]]
                ids = dates(path)
                span = tuple(path[ids[0] : ids[-1] + 1])
                if not k and label == LABEL:
                    baseline[u] = span
                if k == 1 and span != baseline[u]:
                    count["changed"] += 1
                if k == 2 and span not in spans[0] | spans[1]:
                    count["new"] += 1
                paths[k].add(tuple(path))
                spans[k].add(span)
                J["forecasts"](path, B["indices"](path))
                reading = T["observe"](path, books, marks)
                assert all(T["tables"](reading))
                training.add(reading[2:])
                if label == LABEL:
                    records[(*setup, u)] = reading
                for x, y in pairwise(ids):
                    leg = tuple(path[x - 1 : y + 1])
                    seen.add(leg)
                    assert T["duration"](leg, T["SIX"]) == 6 * sum(
                        v in SELECTED for v in leg[2:-1]
                    )
                panel[u] = (path, marks[1], gaps(path, marks[1], forced))
                count[k] += 1
            cycle(panel)
    assert not any(archive.values())
    assert forced == SELECTED
    assert [count[i] for i in range(3)] == [66, 3927, 3597]
    assert (count["changed"], count["new"], count["skipped"]) == (783, 76, 10)
    assert [len(s) for s in spans] == [14, 74, 35] and len(set.union(*spans)) == 93
    assert len(paths[2] - (paths[0] | paths[1])) == 329
    assert count["native"] == 4098
    print("distinct paths at 65", len(training), "gaps", len(seen))
    # These two comparisons also repeat the vector of advances on each gap.
    for left, right in T["SIX_PAIRS"]:
        for x, y in zip(records[left][2:], records[right][2:], strict=True):
            assert all(x[2:-1].count(h) == y[2:-1].count(h) for h in SELECTED)
    T["proof"](records)
    extra, extra_spans = J["check"](
        B, contacts, pulses, menu[LABEL][3], rows, sources[LABEL]["sink"]
    )
    journals = load(
        "rotation/prefixes.json.gz",
        "6d6c5808086878197e98507fd281adfbf39c68fe1d55f5593298fcc316c2091a",
    )
    for left, right in T["PLAIN"] + T["FULL"] + T["SIX_PAIRS"]:
        pairs = []
        for key in [left, right]:
            plain, marked = journals[",".join(map(str, key))]
            a, b = (B["through"](journal, 45) for journal in [plain, marked])
            assert len(a) == len(b) == 90
            assert (
                tuple(e["latestForeignCredit"] for e in b if e["kind"] == "credit")[-3:]
                == records[key][1]
            )
            pairs.append((a, b))
        assert pairs[0][0] == pairs[1][0]
        assert (pairs[0][1] == pairs[1][1]) == ((left, right) not in T["PLAIN"])
    out, first, held = load("rotation/hold.json.gz", HOLD)
    assert first == rows["166"][0] and sorted(map(int, held)) == donors
    r = {int(h): v for h, v in menu[LABEL][2].items()}
    for key, value in out.items():
        assert r.setdefault(int(key), value) == value
    held_paths = set()
    held_spans = set()
    paid = set()
    sink = sources[LABEL]["sink"]
    for h in donors:
        setup, shots = held[str(h)]
        contacts(setup, r, h, sink)
        assert not setup.keys() & QUIET and sorted(map(int, shots)) == pulses
        for u in pulses:
            books, marks = shots[str(u)]
            path = contacts(books, r, u, sink)
            assert B["score"](path, marks) == "correct"
            assert marks == [54 + path[1:j].count(8) for j in B["indices"](path)[65]]
            assert marks[2] == NEXT[marks[1]]
            ids = dates(path)
            gaps(path, marks[1], forced)
            reading = T["observe"](path, books, marks)
            assert all(T["tables"](reading))
            paid.add(reading[2:])
            for x, y in pairwise(ids):
                leg = tuple(path[x - 1 : y + 1])
                assert T["duration"](leg, T["SIX"]) == 6 * sum(
                    v in SELECTED for v in leg[2:-1]
                )
            J["forecasts"](path, B["indices"](path))
            held_paths.add(tuple(path))
            held_spans.add(tuple(path[ids[0] : ids[-1] + 1]))
            count["hold"] += 1
    assert len(extra) == 71 and len(extra_spans) == 25
    assert len(extra - set.union(*paths) - held_paths) == 5
    assert not extra_spans - set.union(*spans) - held_spans
    assert len(training) == 70 and len(seen) == 36
    assert count["hold"] == 3927 and len(held_paths - set.union(*paths)) == 578
    assert len(held_spans - set.union(*spans)) == 20 and len(paid - training) == 14
    print(
        "holdout totals, new full paths, spans and 65 path pairs",
        count["hold"],
        len(held_paths - set.union(*paths)),
        len(held_spans - set.union(*spans)),
        len(paid - training),
    )
    print("timely forecasts and cycles", count, "unique spans", len(set.union(*spans)))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
