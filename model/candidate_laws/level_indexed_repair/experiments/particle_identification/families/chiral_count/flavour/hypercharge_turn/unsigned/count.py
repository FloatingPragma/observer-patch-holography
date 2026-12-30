"""Exact consequences of two folded character counts and a sign-blind pair comparison."""

from collections import Counter, defaultdict
from fractions import Fraction
from functools import cache
from itertools import combinations_with_replacement, product
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
PREV = run_path(str(HERE.parent / "count.py"))
LIB = PREV["LIB"]
F, ONE, THREE, ANTI = (LIB[k] for k in ("Field", "ONE", "THREE", "ANTI"))
MAX_COST = 431  # strict 36 Tr(Y²) < 432


@cache
def trace(field):
    actual = field.traces()
    integers = tuple(map(int, actual))
    assert actual == integers
    return integers


def key(fields):
    return tuple(sorted((f.colour.p, f.colour.q, f.weak, f.q) for f in fields))


def blocks(colours, weak, size):
    options = []
    for c, q in product(colours, range(-20, 21)):
        f = F(c, weak, q)
        if q and f.allowed() and trace(f)[2] <= MAX_COST:
            options.append(f)
    for fs in combinations_with_replacement(options, size):
        t = tuple(map(sum, zip(*(trace(f) for f in fs)))) if fs else (0,) * 8
        if t[2] <= MAX_COST:
            yield fs, t


def catalog():
    admitted = set()
    for block in PREV["colour_blocks"]():
        n = Counter()
        for p, q, w, k, _, _, _ in block:
            n[min(k, 6 - k)] += w * LIB["Colour"](p, q).dimension
        if n[1] == n[2] == 18:
            admitted.add(tuple(sorted(w for _, _, w, *_ in block)))
            assert all((p, q) in ((1, 0), (0, 1)) for p, q, *_ in block)
    assert admitted == {(1,) * 6 + (2,) * 3}
    # Colourless weak dimension >=3 costs >=2, beyond the residual 3/2.
    # Zero-charge gauge singlets have no effect on the bins or trace budget.
    singlets = defaultdict(list)
    for n in range(MAX_COST // 36 + 1):
        for fs, t in blocks((ONE,), 1, n):
            singlets[t[6], t[7]].append((fs, t[2]))
    coloured = list(blocks((THREE, ANTI), 1, 6))
    weak = [row for n in range(4) for row in blocks((ONE,), 2, n)]
    rows = {}
    for qs, qt in blocks((THREE, ANTI), 2, 3):
        for rs, rt in coloured:
            if qt[3] + rt[3] or qt[5] + rt[5]:
                continue
            for ls, lt in weak:
                if qt[4] + lt[4]:
                    continue
                g = qt[6] + rt[6] + lt[6]
                cubic = qt[7] + rt[7] + lt[7]
                for es, ec in singlets[-g, -cubic]:
                    cost = qt[2] + rt[2] + lt[2] + ec
                    if cost > MAX_COST:
                        continue
                    fs = qs + rs + ls + es
                    tw, tc, s, *anomalies = LIB["sum_traces"](fs)
                    assert tc == 12 and tw in (10, 12) and not any(anomalies)
                    assert s == cost and all(abs(f.q) == 3 for f in ls)
                    rows[key(fs)] = (
                        Fraction(tw, 2),
                        Fraction(s, 36),
                        len(es),
                        sum(f.colour == THREE for f in qs),
                    )
    return rows


def same_phase(n, same):
    entries = [1] * n + [-1] * (3 - n)
    return Fraction(
        sum(a == (b if same else -b) for a, b in product(entries, repeat=2)), 9
    )


def main():
    rows = catalog()
    by_budget = Counter((iw, s) for iw, s, _, _ in rows.values())
    assert by_budget == {
        (5, 5): 2,
        (5, 7): 4,
        (5, 9): 6,
        (5, 11): 6,
        (6, 6): 2,
        (6, 8): 4,
        (6, 10): 8,
    }
    family = (
        F(THREE, 2, 1),
        F(ANTI, 1, -4),
        F(ANTI, 1, 2),
        F(ONE, 2, -3),
        F(ONE, 1, 6),
    )
    mirror = tuple(
        F(LIB["Colour"](f.colour.q, f.colour.p), f.weak, -f.q) for f in family
    )
    family_mixes = {key(family * n + mirror * (3 - n)) for n in range(4)}
    both_pure = {key(family * 3), key(mirror * 3)}
    selected = {roster for roster, (_, s, ns, _) in rows.items() if s == 10 and ns == 3}
    assert selected == family_mixes
    assert Counter(ns for _, s, ns, _ in rows.values() if s == 10) == {1: 2, 3: 4, 5: 2}
    assert {roster for roster, (*_, n) in rows.items() if n in (0, 3)} == both_pure

    def profile(fields):
        # Each bin is the entire irrep up to simultaneous conjugation.
        return Counter(
            min(
                (f.colour.p, f.colour.q, f.weak, f.q),
                (f.colour.q, f.colour.p, f.weak, -f.q),
            )
            for f in fields
        )

    assert profile(family * 3) == profile(family * 2 + mirror)
    for n in range(4):
        same, opp = same_phase(n, True), same_phase(n, False)
        assert (
            same == Fraction(1, 2) * (1 + Fraction((2 * n - 3) ** 2, 9))
            and opp == 1 - same
        )
        assert (same + opp) / 2 == Fraction(1, 2)
        if n in (1, 2):
            assert {same, opp} == {Fraction(4, 9), Fraction(5, 9)}
    # Same-family sampling gives identical marginals to independent family
    # selection but the directions of the sampled doublets always match.
    signed = (1, 1, -1)
    pairs = [(i, i) for i in range(3)]
    assert (
        Counter(i for i, _ in pairs)
        == Counter(range(3))
        == Counter(j for _, j in pairs)
    )
    assert Fraction(sum(signed[i] == signed[j] for i, j in pairs), len(pairs)) == 1
    assert same_phase(2, True) == Fraction(5, 9)

    # Independent family draws and fair marginal conjugations can still share
    # an identity-dependent relative conjugation that forces agreement.
    shared = (-1, 1)
    for first, second in product(signed, repeat=2):
        choices = [(first * bit, second * bit) for bit in shared]
        assert all(sum(pair[j] for pair in choices) == 0 for j in (0, 1))
        assert all(first * left == second * right for left, right in choices)

    def fringe(p):
        return (1 + 3 * p) / 4

    assert (fringe(Fraction(4, 9)), fringe(Fraction(5, 9)), fringe(Fraction(1, 2))) == (
        Fraction(7, 12),
        Fraction(2, 3),
        Fraction(5, 8),
    )
    estimated = Fraction(2, 3)
    assert estimated - Fraction(1, 18) > Fraction(5, 9)
    print("32 unsigned-compatible charged rosters:", dict(sorted(by_budget.items())))
    print(
        "All 14 at Iw=6 have three |Y|=1/2 colourless doublets. A pair probability outside [4/9,5/9] selects the ordinary roster or its conjugate among all 32."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
