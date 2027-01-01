"""Recover the downstream phase from the purchaser's two contact directions."""

import gzip
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
SRC = run_path(str(HERE / "check.py"))
P, A, C, X = 1, 2, 4, 5


def widths(n):
    d = [1, 3]
    for _ in range(2, n + 1):
        d.append(3 * d[-1] - d[-2])
    return d


def replies(n, phase, m):
    u, v = widths(n)[-2:]
    return (u * m + phase) // v


def bits(n, phase):
    return tuple(
        replies(n, phase, m + 1) - replies(n, phase, m) for m in range(widths(n)[-1])
    )


def index(doors, previous):
    # Map preceding door numbers (or virtual predecessors at opening)
    # to the phase residue by adding one station at a time.
    phase = 0
    for n, d in enumerate(reversed(previous), 1):
        j = len(previous) - n
        left = 1 + (doors[j].index(j - 1) - d - 1) % 3
        if j + 1 == len(previous):
            phase = 3 - left
        else:
            right = 1 + (doors[j].index(j + 1) - d - 1) % 3
            prior, u = widths(n)[-3:-1]
            phase += (3 - left) * u - (right > left) * prior
        assert 0 <= phase < widths(n)[-1]
    return phase


def advance(doors, s):
    after = list(s)
    j = 0
    while 0 <= j < len(s):
        after[j] = (after[j] + 1) % 3
        j = doors[j][after[j]]
    return tuple(after), int(j == -1)


def survey():
    # Door rotations are absorbed by all starting positions. Mirror order
    # at every nonterminal, with either orientation at each station.
    count = 0
    for n in range(1, 6):
        u, v = widths(n)[-2:]
        for k in range(v):
            b = bits(n, k)
            assert sum(b) == u
        for mirror in product((0, 1), repeat=n - 1):
            doors = [
                [j - 1, j + 1, n] if f else [j - 1, n, j + 1]
                for j, f in enumerate(mirror)
            ] + [[n - 2, n, n]]
            for s in product(range(3), repeat=n):
                p = index(doors, s)
                after, answer = advance(doors, s)
                assert answer == (p + u) // v and index(doors, after) == (p + u) % v
                count += 1
    return count


def recover(n, totals, multiplicity):
    """One cumulative total per prefix, summed over all arms."""
    u, v = widths(n)[-2:]
    assert len(totals) == v - 1
    greater = {0: multiplicity, v: 0}
    for t, paid in enumerate(totals, 1):
        q, b = divmod(u * t, v)
        greater[v - b] = paid - multiplicity * q
    return tuple(greater[k] - greater[k + 1] for k in range(v))


def two_arms():
    w = [bits(2, p) for p in range(8)]
    for i, j in product(range(8), repeat=2):
        z = [replies(2, i, t) + replies(2, j, t) for t in range(1, 8)]
        assert recover(2, z, 2) == tuple((i, j).count(k) for k in range(8))
        if i != j:
            # Choose the comparison point knowing only the unordered pair.
            tests = [w[p][(t + 2) % 8] - w[p][t] for t in range(5) for p in (i, j)]
            assert any(a != b for a, b in zip(tests[::2], tests[1::2], strict=True))


def predict(row):
    doors, books = SRC["replay"](row)
    local = [[v - A if v != X else 3 for v in d] for d in doors[A : C + 1]]
    table = {index(local, s): s for s in SRC["allowed"](doors)}
    assert set(table) == set(range(21))
    # P opens a question at each issue to A. The next issue closes it.
    to_a = doors[P].index(A)
    marks = [i for i, d in enumerate(books[P]) if d == to_a]
    observed = [books[P][u + 1 : v].count(3 + A) for u, v in zip(marks, marks[1:])]
    assert set(observed) == {0, 1}
    census = recover(3, [sum(observed[:k]) for k in range(1, 21)], 1)
    assert sorted(census) == [0] * 20 + [1]
    p = census.index(1)
    predicted = []
    for k in range(20, len(marks)):
        state = table[(p + 8 * k) % 21]
        predicted.append((state, SRC["trial"](doors, state, A)[1]))
    # Only after all forecasts have been made read the downstream books.
    records = SRC["labels"](doors, books)
    assert predicted == records[20:]
    assert all(
        r == replies(3, p, i + 1) - replies(3, p, i) for i, r in enumerate(observed)
    )
    return len(predicted)


def main():
    if not __debug__:
        raise SystemExit("Enable assertions")
    print(survey(), "starting positions and orientations, lengths one through five")
    two_arms()
    data = gzip.decompress((HERE / "books.json.gz").read_bytes())
    assert sha256(data).hexdigest() == SRC["DIGEST"]
    counts = [predict(r) for r in json.loads(data) if r["funds"] == [600, 0]]
    assert sorted(counts) == [67] * 8 + [68] * 4
    print(sum(counts), "downstream triples and complete trips forecast from P")


if __name__ == "__main__":
    main()
