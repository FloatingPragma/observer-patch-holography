"""Predict last doors using only records already delivered at each cut."""

from collections import Counter, defaultdict
from gzip import decompress
from hashlib import sha256
from itertools import combinations, product
import json
from pathlib import Path
from runpy import run_path

PC = run_path(str(Path(__file__).resolve().with_name("phase_cuts.py")))
R, E = PC["R"], PC["E"]
A, B, C, D = range(4)
P = R["P"]


def local_marks(w, doors, words, states, cuts):
    """W needs just the D marks in its five most recent receipts."""
    history = words[w][::2]
    first = next(i + 1 for i, cut in enumerate(cuts) if cut[w] > history.index(4 + D))
    assert first <= 82
    home = doors[D].index(w)
    for start in (81, 136):
        seen = set()
        table = Counter()
        for i in range(start, start + 55):
            k = cuts[i][w]
            assert k >= 8
            flags = tuple(s == 4 + D for s in reversed(history[k - 8 : k]))
            back = any(flags[:2])
            forecast = 0 if back else 1 if any(flags[2:5]) else 2
            assert sum(flags) == 1
            lag = flags.index(True)
            assert forecast == (lag + 1) // 3
            seen.add((flags, forecast))
            own = words[w][: 2 * k]
            j = 2 * (k - 1 - lag)
            assert own[j] == 4 + D
            assert own[j + 1 :].count(doors[w].index(D)) == forecast
            # Only now use D's book as the answer key.
            target = states[i][D]
            assert target == words[D][2 * cuts[i][D] - 1]
            assert (target - home) % 3 == forecast and (target == home) == back
            table[states[i][w], forecast] += 1
        assert len(seen) == 8
        for size, binary in ((1, True), (4, False)):
            for places in combinations(range(8), size):
                data = defaultdict(set)
                for flags, label in seen:
                    key = tuple(flags[i] for i in places)
                    data[key].add(label == 0 if binary else label)
                assert max(map(len, data.values())) > 1
        for d in range(3):
            if doors[w][d] == D:
                assert [table[d, r] for r in range(3)] == [0, 8, 8]
            else:
                count = 5 if doors[w][d] == B else 8
                assert [table[d, r] for r in range(3)] == [count] * 3
        assert sorted(table.values()) == [5] * 3 + [8] * 5
    return first


def reply(doors, state, visited=None):
    """One isolated grant to A on the known chart. No initial hands."""
    last = list(state)
    v = A
    while v in range(4):
        if visited is not None:
            visited.add(v)
        last[v] = (last[v] + 1) % 3
        v = doors[v][last[v]]
    assert v in (P, R["SINK"])
    return int(v == P), tuple(last)


def dictionary(doors):
    allowed = set()
    for x in product(range(3), repeat=4):
        to = [doors[i][d] for i, d in enumerate(x)]
        if all(j not in range(4) or to[j] != i for i, j in enumerate(to)):
            allowed.add(x)
    assert len(allowed) == 55
    first = current = min(allowed)
    states = []
    bits = []
    while current not in states:
        states.append(current)
        bit, current = reply(doors, current)
        assert len(states) <= 55
        bits.append(bit)
    assert set(states) == allowed and current == first
    # At opening a virtual last door is the predecessor of the first issue.
    # Once every reader has paid, all four labels are actual issues.
    bound = 7 if D in doors[A] else 21
    delays = []
    for x in product(range(3), repeat=4):
        visited = set()
        for i in range(1, bound + 1):
            _, x = reply(doors, x, visited)
            if len(visited) == 4:
                assert x in allowed
                delays.append(i)
                break
    assert len(delays) == 81 and max(delays) == bound
    data = {}
    for i, x in enumerate(states):
        key = tuple(bits[i:] + bits[:i])
        assert key not in data
        data[key] = x
    return data


def needed(data, target):
    for k in range(1, 56):
        values = defaultdict(set)
        for prior, x in data.items():
            values[prior[-k:]].add(target(x))
        if all(len(v) == 1 for v in values.values()):
            return k
    raise AssertionError("ambiguous histories")


def purchases(row):
    idx = len(row["sites"]) - 5
    a = row["sites"][idx + 1]
    out = row["doors"][idx].index(a)
    incoming = 3 + row["inlets"][idx].index(a)
    book = bytes.fromhex(row["books"][idx])
    sends = [i for i, x in enumerate(book) if x == out]
    bits = tuple(book[i + 1 : j].count(incoming) for i, j in zip(sends, sends[1:]))
    assert set(bits) == {0, 1}
    return bits


def at_buyer(row, w, doors, states, prior):
    data = dictionary(doors)
    length = needed(data, lambda x: x)
    assert length == (22 if w == A else 54)
    sizes = tuple(needed(data, lambda x: x[j]) for j in range(4))
    assert sizes[-1] == {(A, 33): 22, (A, 5): 22, (A, 138): 21}.get(
        (w, row["sites"][-2]), 54
    )
    decoder = {key[-length:]: x for key, x in data.items()}
    bits = purchases(row)
    assert len(bits) + 1 == len(states)
    for i in range(81, 191):
        # End just before A receives entrance i+1, at P's launch.
        observed = bits[i - length : i]
        assert decoder[observed] == states[i]
        assert data[bits[i - 55 : i]] == states[i]
    for key, x in data.items():
        rel = (x[D] - doors[D].index(w)) % 3
        prior[w][key].add(rel)
    return row["sites"][-2], w, sizes


def main():
    raw = decompress((E["FOUR"] / "books.json.gz").read_bytes())
    assert (
        sha256(raw).hexdigest()
        == "264a80bc1e7e97ea3a82ae38d42497f719d4813bf87177f1c2fc5c1645bc4028"
    )
    prior = {w: defaultdict(set) for w in (A, C)}
    sizes = Counter()
    first = []
    for row in json.loads(raw):
        if row["funds"] != 5400:
            continue
        w, doors, words, n, overlaps = R["replay"](row)
        assert not overlaps
        states = R["trips"](doors, words, n)
        cuts = PC["counts"](doors, words, n)
        first.append(local_marks(w, doors, words, states, cuts))
        sizes[at_buyer(row, w, doors, states, prior)] += 1
    assert max(first) == 38
    assert len(first) == 12 and len(sizes) == 6 and set(sizes.values()) == {2}
    print("1,320 forecasts each at W and P. Latest first mark at entrance", max(first))
    for result in sorted(sizes):
        print("C site, W index, prior bits for A,B,C,D", result)
    for w, table in prior.items():
        assert len(table) == 55
        conflicts = sum(len(v) > 1 for v in table.values())
        print("W index, conflicting rotations without chart", w, conflicts)
        assert conflicts == (15 if w == A else 9)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    main()
