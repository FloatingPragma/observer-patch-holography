"""Recover conditional program probabilities from the pooled first-door reports."""

from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import product
from math import isqrt
from pathlib import Path
from runpy import run_path

PHASE = run_path(str(Path(__file__).with_name("phase.py")))
S, T = PHASE["S"], PHASE["T"]
RHS = ((9,), 0, 0)  # Ordered after all product coordinates.


def cancel(row, basis, key):
    scale = row[key]
    for j, v in basis[key].items():
        new = row.get(j, 0) - scale * v
        if new:
            row[j] = new
        else:
            row.pop(j, None)


def rref(rows):
    basis = {}
    for row in rows:
        w = {j: F(v) for j, v in row.items() if v}
        while w:
            k = min(w)
            if k == RHS:
                raise ValueError("Inconsistent measurements")
            if k not in basis:
                basis[k] = {j: v / w[k] for j, v in w.items()}
                break
            cancel(w, basis, k)
    for k in sorted(basis, reverse=True):
        for j in list(basis[k]):
            if j != k and j in basis:
                cancel(basis[k], basis, j)
    return basis


def determined(form, basis):
    # Start with zero right side, subtract solved rows, read the opposite sign.
    w = form.copy()
    for key in form:
        if key in basis:
            cancel(w, basis, key)
    value = -w.pop(RHS, F(0))
    if not w:
        return value
    return None


def z(s, a, b):
    return s, min(a, b), max(a, b)


def marginal(s, a):
    return Counter(z(s, a, b) for b in T)


def witnesses(reports, law, door):
    # Joint reports whose positivity certifies the divisors.
    must = set()
    for (
        word
    ) in "141213 111415 341414 154511 444514 441433 131523 441434 443214".split():
        w = tuple(map(int, word))
        key = (door, w[-2 * door :] + w[: -2 * door])
        assert law[key] > 0
        options = [{(s, a), (s, b)} for (s, a, b), r in reports.items() if r == key]
        must.update(set.intersection(*options))
    assert len(must) == 14
    return must


def recover(reports, law):
    result = {}
    for door in range(3):
        positive = witnesses(reports, law, door)
        states = [s for s in S if s[0] == door]
        counts = defaultdict(Counter)
        for s, a, b in product(states, T, T):
            counts[reports[s, a, b]][z(s, a, b)] += 1
        assert len(counts) == 140 and len(states) == 18
        rows = [dict(v) | {RHS: 54 * law[r]} for r, v in counts.items()]
        rows.extend(
            dict(Counter(z(s, a, b) for a, b in product(T, T))) | {RHS: 1}
            for s in states
        )
        trace = []
        for _ in range(6):
            basis = rref(rows)
            known = {}
            for s, a in product(states, T):
                value = determined(marginal(s, a), basis)
                if value is not None:
                    assert value >= 0
                    known[s, a] = value
            trace.append((len(basis), len(known)))
            rows = list(basis.values())
            for (s, a), p in known.items():
                for b in T:
                    k = z(s, a, b)
                    if (s, b) in known:
                        if a <= b:
                            rows.append({k: 1, RHS: p * known[s, b]})
                    else:
                        pair = determined({k: 1}, basis)
                        if pair is not None and (s, a) in positive:
                            assert p > 0
                            rows.append(dict(marginal(s, b)) | {RHS: pair / p})
            for s, a in product(states, T):
                if (s, a) in known:
                    continue
                value = determined({z(s, a, a): 1}, basis)
                if value is not None:
                    root = F(isqrt(value.numerator), isqrt(value.denominator))
                    assert root * root == value
                    rows.append(dict(marginal(s, a)) | {RHS: root})
        print("Door", door, trace)
        assert trace == [
            (155, 49),
            (253, 67),
            (283, 89),
            (339, 90),
            (344, 101),
            (369, 108),
        ]
        result.update(known)
    return result


def pool(reports, q):
    out = Counter()
    for (s, a, b), r in reports.items():
        out[r] += q[s, a] * q[s, b] / 54
    return out


def boundary(rows, reports, paths, m):
    x, y = (0, 0, 0, 0), (0, 2, 1, 2)
    a, b = (33, 3), (7, 0)
    left = {(s, t): F(1, 6) if s != x else F(0) for s, t in product(S, T)}
    left[x, a], left[x, b] = F(13, 24), F(11, 24)
    right = left.copy()
    right[x, a], right[x, b] = left[x, b], left[x, a]
    right[y, a], right[y, b] = F(1, 4), F(1, 12)
    assert pool(reports, left) == pool(reports, right)
    assert all(sum(q[s, t] for t in T) == 1 for q, s in product((left, right), S))
    assert all(sum(right[s, t] - left[s, t] for s in S) == 0 for t in T)
    assert all(reports[y, t, u] == reports[y, t, t] for t, u in product(T, T))
    assert all(reports[x, t, t] == reports[y, t, t] for t in (a, b))
    assert [m[s, t] for s, t in product((x, y), (a, b))] == [0, 1, 0, 0]
    assert sum((right[k] - left[k]) * m[k] for k in left) / 54 == F(1, 648)
    inside = PHASE["R"]["TEST"]["project"]
    for s in (x, y):
        assert inside(rows[s, a], (33, 7)) != inside(rows[s, b], (33, 7))
    first, second = reports[x, a, b], reports[x, b, a]
    assert (first, second) == ((0, (1, 1, 4, 4, 1, 3)), (0, (4, 5, 1, 1, 1, 3)))

    def consecutive(q):
        return (
            sum(
                q[s, t] * q[s, u] * q[s, v]
                for s, t, u, v in product(S, T, T, T)
                if reports[s, t, u] == first and reports[s, u, v] == second
            )
            / 54
        )

    assert consecutive(right) - consecutive(left) == -F(143, 373248)

    def work(q):
        totals = Counter()
        for k, v in q.items():
            for path in paths[k]:
                totals[k[1][0], path] += v
        return totals

    assert work(left) != work(right)
    print("Same reports, missed share +1/648. Two consecutive reports distinguish.")
    # Even retaining all 87 path means need not determine a boundary law.
    x, y = (0, 1, 0, 0), (0, 1, 0, 2)
    a, b = (7, 0), (7, 3)
    left = {(s, t): F(1, 6) if s not in (x, y) else F(0) for s, t in product(S, T)}
    right = left.copy()
    left[x, a] = left[y, b] = right[x, b] = right[y, a] = F(1)
    assert pool(reports, left) == pool(reports, right)
    assert work(left) == work(right)
    assert all(m[s, t] == 0 for s, t in product((x, y), (a, b)))
    print("Second ambiguity keeps all 87 path means and the missed share.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Use assertions.")
    rows, answers, paths, m = PHASE["measure"]()
    reports = PHASE["reports"](answers)
    q = {}
    for i, s in enumerate(S):
        weights = [(i + 2) ** j for j in range(6)]
        q.update({(s, t): F(w, sum(weights)) for t, w in zip(T, weights, strict=True)})
    assert recover(reports, pool(reports, q)) == q
    boundary(rows, reports, paths, m)
