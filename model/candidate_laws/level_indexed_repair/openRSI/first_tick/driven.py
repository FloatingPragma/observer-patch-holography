"""Exactly six internal states with the actual clock marks from 8."""

from collections import defaultdict
from gzip import decompress
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
A = run_path(str(HERE / "arrival.py"))
F = A["F"]
DIGEST = "e08c5ab18fc85134fb4ac77d6926738ba930c767dbeb0fd0ad29520ffa3bce5a"
STATES = (20, 24, 26, 34, 38, 42)
SKIP = {(20, 139): 26, (26, 140): 20, (34, 181): 42, (42, 182): 34}


def update(state, mark):
    if state in (20, 34):
        extra = (68, 74, 79, 80, 91, 103)
    elif state in (24, 38):
        extra = (86, 92, 115, 127)
    else:
        assert state in (26, 42)
        extra = (68, 85, 103, 105)
    bit = int(mark - 3 * state in (1, 4, 57, *extra))
    return bit, SKIP.get((state, mark), state)


def through_first(books, log, i):
    """Include the common outgoing triple in 19’s signed past, before the answer."""
    links = A["DISPATCH"]["routes"](False, books)
    before, _ = A["past"](books, links, 7 * i + 6)
    assert len(before[1]) == 6 * i + 1
    return before, tuple((j, g) for u, j, g in log if u == 8 and j < len(before[1]))


def check():
    data = decompress((HERE / "direct.json.gz").read_bytes())
    assert sha256(data).hexdigest() == DIGEST
    records = json.loads(data)
    assert len(records) == 704
    actual = iter(records)
    histories = {}
    clocks = {}
    static = defaultdict(set)
    pulses = defaultdict(set)
    count = 0
    for name, rows in (
        ("even", F["T"]["records"]()),
        ("further", F["C"]["records"]()),
        ("uneven", F["U"]["records"](F["T"])),
    ):
        for row in rows:
            stored = next(actual)
            assert stored[:-1] == [name, *row[:6]]
            pr, s, a, c, n, choices, log, raw = row[:8]
            i = 20 + 2 * s
            marks = stored[-1]
            books = tuple(map(bytes.fromhex, raw))
            delivered = []
            credit = 0
            flags = []
            grants = [(j, g) for u, j, g in log if u == 8]
            last = -1
            for j, b in enumerate(books[1]):
                if b == 0:
                    delivered.append(credit)
                    flags.append(sum(g for t, g in grants if last < t <= j))
                    last = j
                credit += b >= 3
            indices = [j + 1 for j, b in enumerate(books[0]) if b == 3]
            assert len(indices) == 102 and delivered == marks
            bits = tuple(
                {4: 1, 7: 0}[b - a]
                for a, b in zip(indices[:100], indices[1:101], strict=True)
            )
            assert indices[i - 1] == 7 * i + 3 and bits.index(1) + 1 == i
            assert marks[:i] == [3 * k + int(k % 2 == 0) for k in range(1, i + 1)]
            assert clocks.setdefault((i, n), (marks, bits)) == (marks, bits)
            assert (
                flags[:i] == [0] * (i - 1) + [1]
                and sum(flags) == 4
                and set(flags) == {0, 1}
            )
            if i == 20:
                assert [k for k, b in enumerate(flags, 1) if b][:2] == [20, 39]
            state = i
            pulse_state = 0
            pending = False
            for bit, m, flag in zip(bits, marks[:100], flags[:100], strict=True):
                pulses[m, flag].add(bit)
                assert bit == int(flag or pulse_state == 1)
                if pulse_state == 1:
                    pulse_state = 2
                elif pulse_state == 0 and flag:
                    pulse_state = 1
                assert bit == int(flag or pending)
                pending = flag and m in (61, 73, 79, 103, 115, 127)
                static[i, m].add(bit)
                result, state = update(state, m)
                assert result == bit
                count += 1
            if not any((pr, a, c)) and i not in histories:
                histories[i] = (books, log)
    assert next(actual, None) is None and count == 70400
    assert len(clocks) == len({b for _, b in clocks.values()}) == 14
    assert {k for k, v in static.items() if len(v) > 1} == {(20, 140), (34, 182)}
    assert {k for k, v in pulses.items() if len(v) > 1} == {(118, 0), (130, 0)}
    assert sorted(histories) == list(STATES)
    for i, j in combinations(STATES, 2):
        early, late = histories[i], histories[j]
        first, grant = through_first(*early, i)
        other, none = through_first(*late, i)
        assert grant == ((6 * i, 1),) and not none
        assert first == other
        assert (early[0][0][7 * i + 6], late[0][0][7 * i + 6]) == (3, 0)
    return count


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print("Predictions checked", check())
