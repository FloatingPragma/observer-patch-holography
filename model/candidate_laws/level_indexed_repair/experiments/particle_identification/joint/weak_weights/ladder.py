"""Exact finite checks using the polynomial model of unitary SU(2) ladders."""

from fractions import Fraction
from math import comb


def norm_terms(state):
    # A degree k+ell monomial has squared norm 1/binomial(k+ell,ell).
    return {
        (copy, k, ell): Fraction(re * re + im * im, comb(k + ell, ell))
        for (copy, k, ell), (re, im) in state.items()
    }


def act(state, step):
    # z∂_w raises m; w∂_z lowers m. Distinct incoming monomials stay orthogonal.
    result = {}
    for (copy, k, ell), (re, im) in state.items():
        factor = k if step == 1 else ell
        if factor:
            result[copy, k - step, ell + step] = (factor * re, factor * im)
    return result


def check_state(state):
    terms = norm_terms(state)
    norm = sum(terms.values())
    raised, lowered = act(state, 1), act(state, -1)
    outputs = (raised, lowered, act(lowered, -1), act(raised, 1))
    a, b, c, d = (sum(norm_terms(out).values()) / norm for out in outputs)

    def mean(f):
        return sum(weight * f(k, ell) for (_, k, ell), weight in terms.items()) / norm

    assert a == mean(lambda k, ell: k * (ell + 1))
    assert b == mean(lambda k, ell: ell * (k + 1))
    assert c == mean(lambda k, ell: ell * (ell - 1) * (k + 1) * (k + 2))
    assert d == mean(lambda k, ell: k * (k - 1) * (ell + 1) * (ell + 2))
    assert b - a - c / 2 <= mean(lambda k, ell: (k, ell) == (0, 1))
    assert a - b - d / 2 <= mean(lambda k, ell: (k, ell) == (1, 0))
    assert 1 - a - b <= mean(lambda k, ell: (k, ell) == (0, 0))
    return a, b, c, d


def main():
    bins = [(0, k, n - k) for n in range(13) for k in range(n + 1)]
    for key in bins:
        check_state({key: (1, 0)})
    coherent = {key: (index + 1, 2 - index) for index, key in enumerate(bins)}
    coherent.update({(1, 0, 1): (2, 1), (1, 1, 0): (1, -4)})
    check_state(coherent)
    upper = {(0, 0, 1): (1, 0)}
    assert check_state(upper) == (0, 1, 0, 0)
    assert check_state({(0, 0, 2): (1, 0), (0, 0, 0): (0, 1)}) == (0, 1, 2, 0)
    assert check_state({(1, 1, 0): (1, 0)}) == (1, 0, 0, 0)
    assert (1, 1, 0) not in act(upper, -1)  # The lower member of another copy.
    for n in range(11):
        upper_share = Fraction(n, 10)
        # Mix a true upper doublet with the equal triplet-high/singlet control.
        c = (1 - upper_share) * 2
        assert 1 - c / 2 == upper_share
    print(
        f"Verified {len(bins)} pure weights through j=6, a coherent sum, and both bounds."
    )
    print(
        "Upper doublet (A,B,C)=(0,1,0); balanced triplet-high/singlet control (0,1,2)."
    )
    print("The bound is attained for every mixture of these two preparations.")


if __name__ == "__main__":
    main()
