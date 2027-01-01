"""Which comparisons still time the two intervals if the last payer matters?"""

from collections import Counter, defaultdict
from fractions import Fraction as F
from pathlib import Path
from runpy import run_path

Z = run_path(str(Path(__file__).resolve().with_name("challenge.py")))
T = Z["T"]
READERS = {46, 69, 71, 77, 96, 100, 131, 135, 168, 170, 174}
MOVING = {
    (69, 84),
    (96, 79),
    (131, 46),
    (131, 47),
    (135, 44),
    (168, 29),
    (170, 35),
    (174, 27),
}


def arrows(w, r, area):
    start = {u: r["start"][str(u)][0] for u in area}
    pay = defaultdict(list)
    received = defaultdict(list)
    for u in area:
        n = start[u]
        last = None
        for k, (inc, v) in enumerate(w[u]):
            if inc:
                last = k
                n += 1
                j = k
                while j + 1 < len(w[u]) and w[u][j + 1][0]:
                    j += 1
                received[v, u].append(
                    ((u, n + j - k), tuple(q for _, q in w[u][k + 1 : j + 1]))
                )
            elif v in area:
                pay[u, v].append(
                    ((u, n), k - last) if last is not None and k - last <= 3 else None
                )
    es = [
        (z[0], v, z[1], tail)
        for link, seq in pay.items()
        for z, (v, tail) in zip(seq, received[link], strict=True)
        if z
    ]
    assert {(x, y) for x, y, i, j in es} == {
        (x, y) for x, yy in T["F"]["D"]["boundary"](w, start, {})[0].items() for y in yy
    }
    return es


def plus(a, b, scale=1):
    c = a.copy()
    for k, n in b.items():
        v = c.get(k, 0) + scale * n
        if v:
            c[k] = v
        else:
            c.pop(k, None)
    return c


def reduce(row, basis):
    row = row.copy()
    ans = {}
    while row:
        k = max(row)
        if k in basis:
            row = plus(row, basis[k], -row[k])
        else:
            ans[k] = row.pop(k)
    return ans


def pivot(row, basis):
    r = reduce(row, basis)
    if r:
        k = max(r)
        basis[k] = {i: F(n, r[k]) for i, n in r.items()}


def equation(x, y):
    return {x: -1, y: 1}


def build(es):
    first = {}
    basis = {}
    for x, y, i, tail in es:
        k = x[0], y[0], i, tail
        row = equation(x, y)
        if k in first:
            pivot(plus(row, first[k], -1), basis)
        else:
            first[k] = row
    return basis


# At either observer the expression is twice the last gap less thirteen
# times the first. The dates are variables, one per observer and credit.
A = {(131, 29): 13, (131, 31): -15, (131, 46): 2}
B = {(170, 20): 13, (170, 23): -15, (170, 35): 2}
FIRST = ((69, 61), (96, 58), 1, (71, 131))
SECOND = ((69, 82), (96, 79), 1, (71, 131))
THIRD = ((46, 107), (71, 70), 3, (96, 100))
FOURTH = ((46, 145), (71, 100), 3, (96, 100))


def compare(fst, snd):
    return plus(equation(*snd[:2]), equation(*fst[:2]), -1)


def kind(e):
    a, b, i, tail = e
    return a[0], b[0], i, tail


def check(key, w, r, size):
    es = arrows(w, r, READERS)
    assert all(1 <= i <= 3 and len(tail) <= 2 for _, _, i, tail in es)
    assert Z["P"]["read"](w, r) == ((20, 29), (23, 31), (35, 46))
    for x, y in zip((20, 23, 35), (29, 31, 46)):
        assert ((170, x), (131, y), 1, ()) in es
    days = Z["existence"](w, r, [(x, y) for x, y, _, _ in es], "168", READERS)
    for stops in (sorted(A), sorted(B)):
        x, y, z = [days[v] for v in stops]
        assert (y - x, z - y) == (4, 26)
    # The component of B8 after keeping just final receipts.
    component = {(170, 35)}
    while True:
        n = len(component)
        for x, y, _, tail in es:
            if not tail and (x in component or y in component):
                component.update((x, y))
        if n == len(component):
            break
    assert component == MOVING
    assert all((x in MOVING) == (y in MOVING) for x, y, _, tail in es if not tail)

    small = build([e for e in es if len(e[-1]) <= 1])
    exception = size == 11 and key[0] == "B"
    for gap in (A, B):
        assert bool(reduce(gap, small)) == exception
    if exception:
        assert {FIRST, SECOND, THIRD, FOURTH} <= set(es)
        x, y = compare(FIRST, SECOND), compare(THIRD, FOURTH)
        assert reduce(x, small)
        both = small.copy()
        pivot(x, both)
        assert reduce(y, both)
        for gap in (A, B):
            assert not reduce(plus(plus(plus(gap, gap), x, -25), y, -13), small)
        # Retain all equalities for the other classes, including late arrivals.
        for omitted in (kind(FIRST), kind(THIRD)):
            rest = build([e for e in es if kind(e) != omitted])
            assert all(reduce(gap, rest) for gap in (A, B))
    counts = Counter(len(z) for _, _, _, z in es)
    print(
        size,
        key[0],
        tuple(counts[j] for j in range(3)),
        len(small),
        exception,
        flush=True,
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    for size in (10, 11):
        arms = set()
        for key, w, r, _ in Z["trials"](size):
            if key[1:] == ("168", "27-50-71"):
                arms.add(key[0])
                check(key, w, r, size)
        assert arms == set("ABC")
