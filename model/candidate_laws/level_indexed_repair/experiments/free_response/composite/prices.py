"""Count globally conserved lane-zero meters, independently of any payment data."""

from collections import Counter
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
layouts = runpy.run_path(str(HERE / "guides.py"))["layouts"]


def kernel(doors):
    # Sparse elimination over F_3, one equation per working home. The
    # collector has fixed price zero and contributes no equation.
    pivots = {}
    for near in doors.values():
        row = {v: 1 for v in near if v in doors}
        while row:
            first = min(row)
            value = row.pop(first)
            if first not in pivots:
                pivots[first] = {i: x * value % 3 for i, x in row.items()}
                break
            for i, x in pivots[first].items():
                new = (row.get(i, 0) - value * x) % 3
                if new:
                    row[i] = new
                else:
                    del row[i]
    free = sorted(doors.keys() - pivots.keys())
    vectors = {i: tuple(int(i == k) for k in free) for i in free}
    for i in sorted(pivots, reverse=True):
        vectors[i] = tuple(-sum(c * vectors[j][k] for j, c in pivots[i].items()) % 3
                           for k in range(len(free)))
    assert all(sum(vectors[j][k] for j in near if j in doors) % 3 == 0
               for k in range(len(free)) for near in doors.values())
    return vectors, len(free)


def rank(doors):
    # Independent check. Use the highest occupied bit as pivot, storing
    # positive and negative entries in two disjoint masks.
    pivots = {}
    for near in reversed(list(doors.values())):
        a, b = sum(1 << v for v in near if v in doors), 0
        while a | b:
            if a.bit_length() < b.bit_length():
                a, b = b, a
            k = a.bit_length()
            if k not in pivots:
                pivots[k] = (a, b)
                break
            d, c = pivots[k]  # Add the negative of this pivot row.
            left, right = ~(a | b), ~(c | d)
            a, b = (a & right) | (c & left) | (b & d), (b & right) | (d & left) | (a & c)
            assert not a & b and (a | b).bit_length() < k
    return len(pivots)


def solve(vectors, readings):
    """Return the number of extensions and one witness in the free basis."""
    basis = {}
    size = len(next(iter(vectors.values())))
    for i, target in readings:
        row = vectors[i] + (target,)
        for k in range(size):
            if not row[k]:
                continue
            if k not in basis:
                basis[k] = tuple(x * row[k] % 3 for x in row)
                break
            row = tuple((x - row[k] * y) % 3 for x, y in zip(row, basis[k]))
        else:
            if row[-1]:
                return 0, None
    choice = [0] * size
    for k in sorted(basis, reverse=True):
        choice[k] = (basis[k][-1] - sum(x*y for x, y in zip(basis[k][:-1], choice))) % 3
    return 3 ** (size - len(basis)), choice


def evaluate(vectors, choice):
    return {i: sum(x*y for x, y in zip(vector, choice)) % 3 for i, vector in vectors.items()}


def survey(doors):
    vectors, size = kernel(doors)
    assert size == len(doors) - rank(doors)
    counts, selected = Counter(), {}
    for group in sorted(layouts(doors.__getitem__, doors, doors.__contains__)):
        w, _, _, _, x, a, _, c, n, _ = group
        if not any(vectors[w]):
            counts["zero"] += 1
            continue
        target = [(w, 1), (x, 2), (a, 0), (c, 0), (n, 0)]
        count, fit = solve(vectors, target)
        normalized = 3 ** (size - 1)
        kind = "forced" if count == normalized else "choice" if count else "excluded"
        counts[kind, count] += 1
        if kind in selected:
            continue
        options = {}
        if count:
            options["fit"] = evaluate(vectors, fit)
        if count < normalized:
            for i, expected in target[1:]:
                for price in range(3):
                    if expected != price:
                        number, other = solve(vectors, [(w, 1), (i, price)])
                        if number:
                            options["other"] = evaluate(vectors, other)
                            break
                if "other" in options:
                    break
            assert "other" in options
        for key, q in options.items():
            assert q[w] == 1 and all(q[i] == v for i, v in target) == (key == "fit")
            assert all(sum(q.get(i, 0) for i in row) % 3 == 0 for row in doors.values())
        selected[kind] = group, options
    return size, counts, selected
