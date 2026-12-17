"""Two connected-cut failures and the role of a supplied regional baseline."""

from fractions import Fraction
from itertools import combinations, product
from math import comb, log, pi

import pytest
from sympy import Matrix

from . import q_union as u

ALL = frozenset(u.HOMES)
MATCHED = {frozenset(e) for e in u.PAIRS}
OTHER = {frozenset(e) for e in combinations(ALL, 2)} - MATCHED


def star(s, r):
    return min(len(s & r), len(s - r))


def contrast(f, left, right):
    a, b = set(left), set(right)
    return f(a) + f(b) - f(a & b) - f(a | b)


def tripartite(f):
    return sum(
        (-1) ** (k + 1) * f(frozenset(r))
        for k in (1, 2, 3)
        for r in combinations("ADB", k)
    )


@pytest.mark.parametrize("angle, p", [(-pi / 12, 0.25), (0, 0.5), (pi / 12, 0.75)])
def test_connected_regions(angle, p):
    sector, h, _ = u.apparatus()
    psi, words = u.trial(sector, h, angle)
    signs = u.crossing(sector, psi)

    def z(r):
        return u.edge_value(signs, r)

    def completed(r):
        return u.entropy(words, r, False) + z(r)

    # All four regions of each comparison are intervals on J-A-B-C-D-L.
    assert signs["AD"] == pytest.approx(p, abs=6e-14)
    assert tripartite(z) == pytest.approx(-(1 - p / 2) * log(4 / 3), abs=6e-14)
    assert z("AD") == pytest.approx((1 - p) * log(2), abs=6e-14)
    assert contrast(z, "ABC", "BCD") == pytest.approx(-(1 - p) * log(2), abs=6e-14)
    loss = p * log(2 * p) + (1 - p) * log(2 * (1 - p))
    assert contrast(completed, "AJ", "ABCD") == pytest.approx(-loss, abs=6e-14)

    # Calibrate the graph from the routed signs, predict the sharp count bank.
    equal = {frozenset(e): v for e, v in signs.items()}
    for e in OTHER:
        rate = sum(v for w, v in words.items() if len(e.intersection(w)) != 1)
        assert equal[e] == pytest.approx(rate, abs=6e-14)
    for k in range(7):
        for region in combinations(ALL, k):
            r = set(region)
            split = set(u.splits(r))
            direct = sum(
                v * log(comb(len(split), len(split.intersection(w))))
                for w, v in words.items()
            )
            offset = log(2) / 2 * sum(star(e, r) for e in OTHER)
            offset += log(4 / 3) / 2 * star(ALL, r)
            cut = log(3) / 4 * sum(star(ALL - e, r) for e in MATCHED)
            cut += sum(
                log(2) / 2 * equal[e] * star(e, r)
                + log(4 / 3) / 4 * (1 - equal[e]) * star(ALL - e, r)
                for e in OTHER
            )
            assert cut - offset == pytest.approx(direct, abs=6e-14)


def test_common_star_graph_after_fixed_offsets():
    """K+Z is a positive minimum cut if one supplies the nonadditive K below.

    A star on S has its own free centre, so its minimum with unit spokes
    is T(S)=min(|S intersect R|,|S minus R|) for each terminal choice R.
    Its minimizing side is independent of the nonnegative spoke weight.
    Thus averaging these weights over sharp words works for every mixture.
    This construction supplies no independent measurement of proper area.
    """
    for k in range(7):
        for region in combinations(ALL, k):
            r = set(region)
            # Work in exp(4 * cost) so every check uses exact rational numbers.
            # K assigns ln(2)/2 to every other pair and ln(4/3)/2 to the full star.
            c = Fraction(4, 3)
            baseline = 4 ** sum(star(e, r) for e in OTHER) * c ** (2 * star(ALL, r))
            fixed = 3 ** sum(star(ALL - e, r) for e in MATCHED)
            split = set(u.splits(r))
            for word in product(*u.PAIRS):
                lower = set(word)
                unlike = {e for e in OTHER if len(e & lower) == 1}
                multiplicity = comb(len(split), len(split & lower))
                # Equal pairs get ln(2)/2, complements of unlike pairs ln(4/3)/4,
                # and complements of matched pairs ln(3)/4.
                cut = fixed * 4 ** sum(star(e, r) for e in OTHER - unlike)
                cut *= c ** sum(star(ALL - e, r) for e in unlike)
                assert baseline * multiplicity**4 == cut


def test_recover_coefficients_from_cuts():
    # No ansatz for relative weights. Take the 31 nontrivial regions modulo
    # complement, with J outside, and solve for all even support sizes.
    def subsets(s, sizes):
        return [frozenset(p) for k in sizes for p in combinations(sorted(s), k)]

    regions = subsets(ALL - {"J"}, range(1, 6))
    supports = subsets(ALL, (2, 4, 6))
    table = Matrix([[star(s, r) for s in supports] for r in regions])
    assert table.shape == (31, 31)
    inverse = table.inv()
    for s in subsets(ALL, (3, 5)):
        for r in regions:
            assert (len(s) - 1) * star(s, r) == sum(star(s - {i}, r) for i in s)
    assert all(tripartite(lambda r, e=e: star(e, r)) == 0 for e in MATCHED | OTHER)

    for order in product(*u.PAIRS):
        lower = frozenset(order)
        # Columns are coefficients of ln 2 and ln 3 in four times sharp Z.
        counts = []
        for r in regions:
            inside = frozenset(u.splits(r))
            m = comb(len(inside), len(inside & lower))
            counts.append({1: [0, 0], 2: [4, 0], 3: [0, 4]}[m])
        coefficients = inverse * Matrix(counts)
        for s, row in zip(supports, coefficients.tolist(), strict=True):
            if len(s) == 2:
                assert row == (
                    [-2, 0] if s in OTHER and len(s & lower) == 1 else [0, 0]
                )
            elif len(s) == 4:
                e = ALL - s
                if e in MATCHED:
                    assert row == [0, 1]
                else:
                    assert row == ([2, -1] if len(e & lower) == 1 else [0, 0])
            else:
                assert row == [-4, 2]
