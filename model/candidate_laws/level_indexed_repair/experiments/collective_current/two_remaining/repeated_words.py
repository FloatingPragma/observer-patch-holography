"""Exact interval certificates from repeated contact records. No fitted durations."""

from collections import Counter, defaultdict
from fractions import Fraction
import gzip
from itertools import groupby
import json
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
reader = run_path(str(HERE / "replies.py"))


def words(row):
    """Incoming slots followed by immediate outgoing sides. Keep payload bits."""
    groups = []
    for issue, block in groupby(bytes.fromhex(row), key=lambda k: (k & 7) < 3):
        data = bytes(block)
        if not issue:
            groups.append((data, b""))
        elif groups:
            groups[-1] = groups[-1][0], data[:3]
    return groups


def matches(pages):
    """Adjacent short and long returns with three identical endpoint reports."""
    books = {int(u): reader["Ledger"](int(u), row) for u, row in pages.items()}
    for u in sorted(reader["region"](123594, 4)):
        if u % 2:
            continue
        seq = words(pages[str(u)])
        assert len(seq) == len(books[u].blocks)
        for i in range(len(seq) - 2):
            if seq[i] != seq[i + 1] or seq[i] != seq[i + 2]:
                continue
            paths = [reader["return_path"](books, u, j, 4) for j in (i, i + 1)]
            if all(paths) and {len(p) for p in paths} == {3, 5}:
                yield books, u, i, paths


def contacts(pages, books, centre, detailed):
    """Match immediate payments on the same panel in each opening."""
    panel = sorted(reader["region"](centre, 3))
    kind = {}
    for u in panel:
        for i, (slots, issues) in enumerate(words(pages[str(u)])):
            kind[u, i] = (u, slots, issues if detailed else None)
    pairs = defaultdict(list)
    for u in panel:
        for i, block in enumerate(books[u].after):
            for v, n in block:
                if v in panel:
                    j = books[v].arrivals[u, n]
                    pairs[kind[u, i], kind[v, j]].append(((u, i), (v, j)))
    return pairs


def repetitions(pairs):
    """Two immediate payments with equal delay give one four-term equation."""
    for events in pairs.values():
        for (a, b), (c, d) in zip(events, events[1:]):
            # The two contacts have the same endpoints in the same direction.
            assert len({a, b, c, d}) == 4
            yield a, b, c, d


def add(row, other, weight):
    for k, x in other.items():
        total = row.get(k, 0) + weight * x
        if total:
            row[k] = total
        else:
            row.pop(k, None)


def certify(rows, u, i):
    """A sum of equalities or a second exact assignment with the same readings."""
    target = {(u, i): -2, (u, i + 1): 3, (u, i + 2): -1}
    equations = sorted(rows, key=lambda row: max(abs(j - i) for _, j in row))
    basis = {}

    def order(node):
        return node[1], node[0] != u, node[0]

    def reduce_row(vec, witness):
        while vec:
            key = max(vec, key=order)
            if key not in basis:
                return key
            other, terms = basis[key]
            weight = -vec[key]
            add(vec, other, weight)
            add(witness, terms, weight)
        return None

    for j, (a, b, c, d) in enumerate(equations):
        eq = {a: -1, b: 1, c: 1, d: -1}
        terms = {j: 1}
        key = reduce_row(eq, terms)
        if key is not None:
            scale = Fraction(1, eq[key])
            basis[key] = ({k: x * scale for k, x in eq.items()},
                          {k: x * scale for k, x in terms.items()})
    remainder, witness = target.copy(), {}
    reduce_row(remainder, witness)
    if not remainder:
        # Check the weighted sum from the original tickets without using pivots.
        check = {}
        for j, weight in witness.items():
            a, b, c, d = equations[j]
            add(check, {b: 1, c: 1}, -weight)
            add(check, {a: 1, d: 1}, weight)
        assert check == target
        return "forced", len(witness)

    # Move one free date, back substitute, then scale the largest move to 1/4.
    free = max(remainder, key=order)
    assert free not in basis
    delta = Counter({free: Fraction(1)})
    for key in sorted(basis, key=order):
        shift = -sum(x * delta[k] for k, x in basis[key][0].items() if k != key)
        if shift:
            delta[key] = shift
    scale = 4 * max(map(abs, delta.values()))
    for key in delta:
        delta[key] /= scale
    assert all(delta[b] - delta[a] == delta[d] - delta[c] for a, b, c, d in equations)
    first = 2 + delta[u, i + 1] - delta[u, i]
    second = 4 + delta[u, i + 2] - delta[u, i + 1]
    assert second != 2 * first
    return "ambiguous", (str(first), str(second))


def report():
    for path in (reader["sample"]["FILE"], reader["sample"]["EXTRA"]):
        for seed, _, pages in json.loads(gzip.decompress(path.read_bytes())):
            for books, u, i, paths in matches(pages):
                assert [len(p) for p in paths] == [3, 5]
                credit = sum(map(len, books[u].blocks[:i + 1]))
                results = [certify(repetitions(contacts(pages, books, u, switch)), u, i)
                           for switch in (False, True)]
                yield seed, u, credit, results


def transfer():
    """Give each run distinct events. Share only the prices of identical types."""
    centre, index = 129376, 27
    by_seed = {}
    for path in (reader["sample"]["FILE"], reader["sample"]["EXTRA"]):
        for seed, _, pages in json.loads(gzip.decompress(path.read_bytes())):
            books = {u: reader["Ledger"](u, pages[str(u)]) for u in reader["region"](centre, 3)}
            by_seed[seed] = contacts(pages, books, centre, True)
    main = by_seed.pop(86067)
    for seed, control in by_seed.items():
        joint = defaultdict(list)
        for run, sample in enumerate((main, control)):
            for key, events in sample.items():
                joint[key].extend((((run, u), i), ((run, v), j))
                                  for (u, i), (v, j) in events)
        yield seed, certify(repetitions(joint), (0, centre), index)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    for row in report():
        print(row)
    for seed, result in transfer():
        print("86067 with", seed, result)
