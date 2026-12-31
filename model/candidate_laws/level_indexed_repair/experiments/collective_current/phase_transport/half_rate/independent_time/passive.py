"""Four local readers forecast future issues in the same settled history."""
from collections import Counter, defaultdict
from functools import cache
import gzip
from hashlib import sha256
from itertools import groupby
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE / "rim.py"))
CLOCK = LAB["SIX"]["CLOCK"]
DIGEST = "c0e50e01b434d65c7da5ed02605a6d525a0bfe770b646c14329fcb16cd686535"
STRIP = bytes(i % 8 for i in range(256))
READERS = (1618, 2008, 2046, 2045)
SENDERS = (1997, 1997, 2045, 2034)
MARKS = (2026, 2028, 1576, 1578)
SWITCH = {(0, 1): "01", (1, 0): "10"}


def layout(level, reverse):
    _, _, _, _, reference = LAB["LAYOUT"](5)
    _, _, rings, chart, sites = LAB["LAYOUT"](level)
    by_address = {z: u for u, z in sites.items()}
    at = {u: by_address[z] for u, z in reference.items()}
    assert set(rings[1]).isdisjoint(at[u] for u in READERS+MARKS)
    if reverse:
        chart = {u: (out, priority[::-1]) for u, (out, priority) in chart.items()}
    return chart, at


def observe(word, slot, pair, absolute=False):
    """Only one received book. Stop before any later reading can vote."""
    first, last = (4, 7) if absolute else (2, 3)
    count = 0
    for j, op in enumerate(word):
        if op % 8 < 3 or (not absolute and op % 8 != slot+3):
            continue
        count += 1
        if count == first:
            earlier = int(bool(op//8 & (1 << pair)))
        if count == last:
            later = int(bool(op//8 & (2 << pair)))
            return ((later, earlier) if pair == 0 else (earlier, later)), j
    raise AssertionError("Reader has not received both marks")


def decide(chart, at, books, absolute=False):
    assert set(books) == {at[u] for u in READERS}
    rows, cuts = [], {}
    for i, (reader, sender) in enumerate(zip(READERS, SENDERS, strict=True)):
        u = at[reader]
        bits, j = observe(books[u], chart[u][1].index(at[sender]), 2*(i//2), absolute)
        rows.append(bits)
        cuts[u, j] = 1 << i
    return rows, cuts


def past(chart, books, cuts, sender, target):
    """Union of actual signed ancestry. Ignore paths outside the enrolled panel."""
    @cache
    def contacts(u):
        return books[u].translate(STRIP)

    @cache
    def before(u, j):
        if j < 0:
            return 0
        result = before(u, j-1) | cuts.get((u, j), 0)
        op = contacts(u)[j]
        if op >= 3:
            v = chart[u][1][op-3]
            if v in books:
                ordinal = contacts(u).count(op, 0, j+1)
                parent = issue(v, u, ordinal)
                assert books[v][parent]//8 == books[u][j]//8
                result |= before(v, parent)
        return result

    @cache
    def issue(u, v, ordinal):
        start = 0 if ordinal == 1 else issue(u, v, ordinal-1)+1
        return contacts(u).index(chart[u][0].index(v), start)

    # Stop just before the issue. Delivery could be later than a decision.
    observed = [before(sender, issue(sender, target, k)-1) for k in range(1, 10)]
    before.cache_clear()
    issue.cache_clear()
    contacts.cache_clear()
    return observed


def spend(chart, at, books):
    """Ask who paid A and count the jobs actually performed afterwards."""
    a, p, c = (at[u] for u in (2034, 2045, 2039))
    out, priority = chart[a]
    cursors, answers = Counter(), []
    paid = Counter()
    senders = {v: [q//8 for q in books[v] if q % 8 == chart[v][0].index(a)]
               for v in priority}
    incoming = ()
    for received, group in groupby(books[a], lambda q: q % 8 >= 3):
        ops = list(group)
        if received:
            incoming = tuple(priority[q % 8-3] for q in ops)
            for v, op in zip(incoming, ops, strict=True):
                assert senders[v][paid[v]] == op//8
                paid[v] += 1
        elif incoming:
            assert len(ops) == len(incoming)
            for q in ops:
                v = out[q % 8]
                slot = chart[v][1].index(a)
                counterpart = [x for x in books[v] if x % 8 == 3+slot]
                assert counterpart[cursors[v]]//8 == q//8
                cursors[v] += 1
            if p in incoming:
                assert set(incoming) <= {p, c} and len(set(incoming)) == len(incoming)
                answers.append((int(c in incoming), len(ops)))
                if len(answers) == 9:
                    return answers
        else:
            cursors.update(out[q % 8] for q in ops)
    raise AssertionError("Missing complete issue window")


def returns(chart, at, books):
    a, p, x, y = (at[u] for u in (2034, 2045, 2020, 2046))
    route = ((p, a, 0), (x, p, 0), (p, y, 0), (y, p, 0),
             (p, x, 0), (x, p, 1), (p, a, 1))
    events, result = {}, {}
    for u in (p, x, y):
        events.update(CLOCK["passages"](u, chart, books[u], 11))
    for k in range(3, 10):
        try:
            trace = CLOCK["walk"](events, route, k)
        except KeyError:
            continue
        assert [q[0] for q in trace] == [-1, 1, 1, 1, 1, 1]
        result[k] = tuple(CLOCK["key"](trace, 2))
    return result


def trials(raw):
    names, words, rows = raw
    assert len(names) == len(set(names)) == 166 and len(rows) == 96
    words = [bytes.fromhex(w) for w in words]
    for row in rows:
        yield {int(u): words[i] for u, i in zip(names, row, strict=True)}


def load():
    raw = gzip.decompress((HERE / "passive.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == DIGEST
    return json.loads(raw)


def gaps(chart, books, u, v):
    slot = chart[u][1].index(v)
    receipts = (q % 8 for q in books[u] if q % 8 >= 3)
    dates = [k for k, op in enumerate(receipts, 1) if op == slot+3]
    assert len(dates) >= 9
    return tuple(b-a for a, b in zip(dates[2:8], dates[3:9], strict=True))


@cache
def reverse_intakes(word):
    result = bytearray()
    for incoming, block in groupby(word, lambda q: q % 8 >= 3):
        if incoming:
            result.extend(8*(q//8)+8-q%8 for q in reversed(list(block)))
        else:
            result.extend(block)
    return bytes(result)


def calibration():
    _, readers, rings, chart, _ = LAB["LAYOUT"](5)
    keys, forecasts = set(), []
    for amounts, doors, pages, shots, _ in LAB["load"]("aliases"):
        assert sum(amounts) == 6
        keys.add((tuple(amounts), tuple(doors)))
        bits = tuple(LAB["shot"](chart, rings[1], readers[1], k, 0, 2, shots[k-3])
                     for k in (3, 4))
        ordinary = {int(u): bytes.fromhex(w).translate(STRIP) for u, w in pages.items()}
        forecasts.append((SWITCH.get(bits, "="), ordinary))
    assert len(keys) == 96
    return forecasts


def score(chart, at, books, expected, stats):
    panel = {at[u]: books[at[u]] for u in READERS}
    labels, cuts = decide(chart, at, panel)
    control, _ = decide(chart, at, panel, absolute=True)
    for i, word in enumerate(labels):
        assert SWITCH.get(word, "=") == expected
        stats["seen", i].add(word)
        stats["control"][i] += SWITCH.get(control[i], "=") != expected
    a, p, c, x, y = (at[u] for u in (2034, 2045, 2039, 2020, 2046))
    causes = past(chart, books, cuts, p, a)
    assert len(causes) == 9 and causes[3] & 12 == 12 and causes[6] == 15
    stats["all"][causes.index(15)+1] += 1
    # Label at P alone fixes the forecast. Only the constant class uses A's
    # fourth reading to resolve which of the two constant values to expect.
    phase = SWITCH.get(labels[3], "=")
    jobs = spend(chart, at, books)
    assert all(n == 1+bit for bit, n in jobs[3:])
    bits = tuple(b for b, _ in jobs)
    predicted = (bits[3],)*6 if phase == "=" else tuple(map(int, phase[::-1]*3))
    first = next((k for k in range(4, 10) if bits[k-1] != predicted[k-4]), None)
    stats["miss"][first] += 1
    stats["phase"][phase, bits[3]] += 1
    rt = returns(chart, at, books)
    assert set(rt) == set(range(3, 10))
    stats["paths"][tuple(k for k in range(3, 9) if rt[k] == rt[k+1])] += 1

    # Post hoc. Time by local receipts alone. When the companion enters
    # after P, the P reading precedes the closing credit by that single bit.
    for u, v in ((p, x), (y, p)):
        assert gaps(chart, books, u, v) == (3,)*6
    observed = gaps(chart, books, a, p)
    after = chart[a][1].index(c) > chart[a][1].index(p)
    assert observed == tuple(3+after*(bits[k-1]-bits[k]) for k in range(3, 9))
    stats["unequal"][observed != (3,)*6] += 1
    for i in range(5):
        if sum(observed[i:i+2]) != 6:
            stats["lost"][i+3] += 1


def check():
    raw, reference = load(), calibration()
    names = ("5/0", "202/0", "202/1")
    assert set(raw) == {f"{name}/{flip}" for name in names for flip in range(2)}
    for name in names:
        level = int(name.split("/")[0])
        base = raw[name+"/0"]
        for flip in range(2):
            chart, at = layout(level, flip)
            stats = defaultdict(Counter)
            for i in range(4):
                stats["seen", i] = set()
            rows = trials(raw[f"{name}/{flip}"])
            for books, ordinary, (expected, old) in zip(rows, trials(base), reference, strict=True):
                assert books.keys() == chart.keys()
                if flip:
                    assert all(reverse_intakes(ordinary[u]) == w for u, w in books.items())
                elif level == 5:
                    assert {u: w.translate(STRIP) for u, w in books.items()} == old
                score(chart, at, books, expected, stats)
            for i in range(4):
                assert stats["seen", i] == {(0, 0), (0, 1), (1, 0), (1, 1)}
            assert stats["all"] == {6: 71, 7: 25}
            assert stats["phase"] == {("=", 0): 54, ("=", 1): 37, ("01", 1): 3, ("10", 0): 2}
            assert stats["paths"] == {(6, 7, 8): 56, (5, 6, 7, 8): 40}
            failures = tuple(stats["control"][i] for i in range(4))
            if level == 5:
                assert failures == ((5, 0, 0, 5) if flip else (0, 0, 0, 0))
                assert stats["miss"] == {None: 74, 8: 15, 9: 7}
                assert stats["unequal"][True] == (0 if flip else 22)
                assert stats["lost"] == ({} if flip else {6: 15, 7: 20})
            else:
                assert failures == ((0, 0, 0, 5) if flip else (5, 0, 0, 0))
                assert stats["miss"] == {None: 96}
                assert stats["unequal"][True] == (5 if flip else 0)
                assert not stats["lost"]
    reverse_intakes.cache_clear()
    print("Both bounded mountings: 96/96 through receipt 9. Whole Level 5: 96/96 through 7, 74/96 through 9.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
