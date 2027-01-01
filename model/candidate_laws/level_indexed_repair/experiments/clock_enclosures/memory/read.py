"""Independent check of interval comparisons from signed books, standard library."""

from collections import Counter, defaultdict
from graphlib import TopologicalSorter
from gzip import decompress
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE / "acquire.py"))
W, N, P, Z, D, Q = CREW = (32670721, 33358336, 33363969, 33358343, 32670726, 32676864)
BASE = "c2c18b679432a93c77c32a531cfa94b1e4772f07f8589edec50eaf5e985f5e78"
TRANSFER = "e2ec1e59c5c4aa40901aa795b2ec136451e470ab13658d5d58b166c690150ef6"


def panels(new=False):
    path = HERE / "transfer.json.gz" if new else LAB["FREE"] / "books.json.gz"
    raw = decompress(path.read_bytes())
    assert sha256(raw).hexdigest() == (TRANSFER if new else BASE)
    data = json.loads(raw)
    chart = {int(s): pair for s, pair in data["chart"].items()}
    assert set(data["runs"]) == ({"1", "2"} if new else {"0", "1", "2", "switch"})
    for family, cases in data["runs"].items():
        assert set(cases) == {"".join(word) for word in product("012", repeat=4)}
        for key, (books, _, _) in cases.items():
            signed = {int(x): bytes.fromhex(word) for x, word in books.items()}
            assert set(CREW) <= signed.keys()
            yield (family, key), signed, chart


def precedences(words, chart):
    """Match payments, then record the latest known receipt from each of six readers."""
    sent, received = {}, {}
    follows = TopologicalSorter()
    for x, word in words.items():
        counts = Counter()
        for i, op in enumerate(word, 1):
            assert op <= 5
            if i == 1:
                follows.add((x, i))
            else:
                follows.add((x, i), (x, i-1))
            peer = chart[x][int(op >= 3)][op % 3]
            direction = op >= 3
            counts[direction, peer] += 1
            ordinal = counts[direction, peer]
            if direction:
                assert peer != -1
                received[peer, x, ordinal] = x, i
            elif peer != -1:
                sent[x, peer, ordinal] = x, i
    assert sent.keys() == received.keys()
    incoming = {}
    for ticket, arrival in received.items():
        incoming[arrival] = sent[ticket]
        follows.add(arrival, sent[ticket])

    latest = {}
    for x, i in follows.static_order():
        row = latest.get((x, i-1), {}).copy()
        if (x, i) in incoming:
            for y, j in latest[incoming[x, i]].items():
                row[y] = max(row.get(y, 0), j)
            if x in CREW:
                row[x] = i
        latest[x, i] = row
    return latest


def context(word, index, size):
    """index is one-based. The current entry belongs to the suffix."""
    return "".join(map(str, word[max(0, index-size):index]))


def prices(size=6):
    name, expected, count = {
        6: ("prices.json", LAB["PRICES"], 1407),
        7: ("seven.json", "bb047e206dd5ca381a0ca80c1935ef5415c1eb98fc98b8c02598ef8b26c8d56a", 2285),
    }[size]
    raw = (HERE / name).read_bytes()
    assert sha256(raw).hexdigest() == expected
    table = {int(x): entries for x, entries in json.loads(raw).items()}
    assert set(table) == set(CREW)
    assert sum(map(len, table.values())) == count
    for entries in table.values():
        for key, value in entries.items():
            assert 0 < len(key) <= size and set(key) <= set("012345")
            assert type(value) is int and value > 0
    return table


def releases(combined):
    yield from panels()
    if combined:
        for (family, key), words, chart in panels(True):
            yield ("x"+family, key), words, chart


def lower(size):
    """Each positive multiple of an inner minus outer interval must be nonpositive."""
    path, home, start, stop = {
        5: ("five.txt", P, 13, 15),
        6: ("six.txt", D, 8, 10),
    }[size]
    records = defaultdict(list)
    for line in (HERE / path).read_text(encoding="ascii").splitlines():
        family, key, *rest = line.split()
        records[family, key].append(tuple(map(int, rest)))
    net = Counter()
    seen = 0
    forced = []
    for case, words, chart in releases(size > 5):
        if case == ("0", "0000"):
            word = words[home]
            assert word[start-1] >= 3 and word[start] < 3 and word[stop-1] >= 3
            forced = [context(word, i, size) for i in range(start+1, stop+1)]
        if case not in records:
            continue
        last = precedences(words, chart)
        for x, a, b, y, c, d, weight in records.pop(case):
            assert x in CREW and y in CREW and x != y and weight > 0
            assert last[y, c][x] >= a and last[x, b][y] >= d
            for reader, first, final, amount in ((x, a, b, -weight), (y, c, d, weight)):
                word = words[reader]
                assert 1 <= first < final <= len(word)
                assert word[first-1] >= 3 and word[final-1] >= 3
                for index in range(first+1, final+1):
                    net[reader, context(word, index, size)] += amount
            seen += 1
    assert not records and min(net.values()) >= 0 and max(net.values()) > 0
    assert forced and all(net[home, key] > 0 for key in forced)
    return seen, sum(v > 0 for v in net.values())


def elapsed(words, table, size=6):
    """Cumulative costs and cumulative number of missing costs at each receipt."""
    dates = {}
    unknown = Counter()
    for x in CREW:
        time = missed = 0
        for i, op in enumerate(words[x], 1):
            code = context(words[x], i, size)
            if code in table[x]:
                time += table[x][code]
            else:
                missed += 1
                unknown[x, code] += 1
            if op >= 3:
                dates[x, i] = time, missed
    return dates, unknown


def line(dates, last):
    """Construct independent offsets making all receipt precedences strict."""
    arcs = {}
    for (x, i), (t, _) in dates.items():
        for y, j in last[x, i].items():
            if x != y:
                difference = dates[y, j][0] - t + 1
                if (y, x) not in arcs or arcs[y, x] < difference:
                    arcs[y, x] = difference
    offsets = dict.fromkeys(CREW, 0)
    for _ in CREW:
        for (u, v), delta in arcs.items():
            offsets[v] = max(offsets[v], offsets[u]+delta)
    for (x, i), (t, _) in dates.items():
        for y, j in last[x, i].items():
            if x != y and dates[y, j][0]+offsets[y] >= t+offsets[x]:
                return False
    return True


def upper(size=6):
    table = prices(size)
    used = set()
    count = entries = 0
    for _, words, chart in releases(size == 7):
        last = precedences(words, chart)
        dates, unknown = elapsed(words, table, size)
        assert not unknown and line(dates, last)
        count += 1
        entries += len(dates)
        for x in CREW:
            used.update((x, context(words[x], i, size)) for i in range(1, len(words[x])+1))
    assert len(used) == sum(map(len, table.values()))
    return count, entries


def transfer():
    table = prices()
    counts = defaultdict(Counter)
    examples = {}
    for case, words, chart in panels(True):
        last = precedences(words, chart)
        dates, unknown = elapsed(words, table)
        stats = counts[case[0]]
        stats["trials"] += 1
        stats["unknown"] += sum(unknown.values())
        stats["operations"] += sum(len(words[x]) for x in CREW)
        if not unknown:
            stats["complete"] += 1
            stats["line"] += line(dates, last)
        here = Counter()
        for (x, b), (end, missed_end) in dates.items():
            for (y, c), (start, missed_start) in dates.items():
                if x == y or not last[y, c].get(x) or last[x, b].get(y, 0) <= c:
                    continue
                for a in range(1, last[y, c][x]+1):
                    if (x, a) not in dates:
                        continue
                    begin, missed_begin = dates[x, a]
                    for d in range(c+1, last[x, b][y]+1):
                        if (y, d) not in dates:
                            continue
                        finish, missed_finish = dates[y, d]
                        here["pairs"] += 1
                        if missed_end != missed_begin or missed_start != missed_finish:
                            continue
                        here["covered"] += 1
                        if finish-start > end-begin:
                            here["failed"] += 1
                            previous = examples.get(case[0])
                            outside, inside = end-begin, finish-start
                            if not previous or inside*previous[-2] > outside*previous[-1]:
                                examples[case[0]] = (case[1], x, a, b, y, c, d, outside, inside)
        stats.update(here)
        stats["rejected"] += here["failed"] > 0
    return dict(counts), examples


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    print("Calibration exclusion", lower(5))
    print("Combined exclusion", lower(6))
    print("Six-code construction", upper())
    print("Seven-code refit", upper(7))
    print("Two new exterior settings", transfer())
