"""Enumerate the literal reports and compress swaps using ordinary colour names."""

from collections import Counter
from itertools import combinations, permutations, product
import json
from pathlib import Path

import numpy as np

from ...runner import check
from . import floor_space as f

SAVED = json.loads(Path(f.__file__).with_suffix(".json").read_bytes())


def test_replay():
    check(f.read(), SAVED)


def enumerate_reports():
    sites = set(range(12))
    found = {1: [], 2: []}
    count = 0
    total = 0
    for vacancies in combinations(sites, 2):
        filled = sites.difference(vacancies)
        for uppers in combinations(filled, 2):
            charged = filled.difference(uppers)
            for lowers in combinations(charged, 2):
                total += 1
                flux = cost = 0
                for i in range(12):
                    if i in charged:
                        flux += -3 if i in lowers else 1
                    cost += flux**2
                assert flux == 0 and cost >= 12
                if cost != 12:
                    continue
                count += 1
                # A charged part needs exactly one lower on its side.
                n = sum(min(lowers) < k < max(lowers) for k in vacancies)
                if n:
                    found[n].append(
                        "".join(
                            "_"
                            if i in vacancies
                            else "U"
                            if i in uppers
                            else "L"
                            if i in lowers
                            else "C"
                            for i in range(12)
                        )
                    )
    assert (total, count) == (83160, 360)
    assert [len(found[i]) for i in (2, 1)] == [60, 120]
    gaps = Counter(s.index("__") for s in found[2] if "__" in s)
    assert gaps == {4: 12, 5: 16, 6: 12}
    return found[2] + found[1]


def signed_words(words):
    result = {}
    for i, word in enumerate(words):
        for left, right in product(permutations("abc"), repeat=2):
            sign = 1
            for triple in (left, right):
                for j, k in combinations(range(3), 2):
                    if triple[j] > triple[k]:
                        sign *= -1
            names = iter(left + right)
            key = "".join(next(names) if c == "C" else c for c in word)
            result[key] = (i, sign)
    assert len(result) == 36 * len(words)
    return result


def swap(words, names, k):
    # Literal site transposition. The word fixes every electric prefix.
    result = np.zeros((len(words), len(words)), dtype=int)
    for term, (j, sign) in names.items():
        mate = term[:k] + term[k : k + 2][::-1] + term[k + 2 :]
        if mate in names:
            i, weight = names[mate]
            result[i, j] += sign * weight
    np.testing.assert_array_equal(result, result.T)
    return result


def test_literal_floor_and_price():
    words = enumerate_reports()
    names = signed_words(words)
    s = swap(words, names, 5)
    # Each determinant product has squared norm 36. Check that the only
    # compressed eigenvalues are -36, 0 and 36, then count the +36 space.
    np.testing.assert_array_equal(s @ s @ s, 36**2 * s)
    twice = s @ s + 36 * s
    assert not twice[:60, 60:].any()
    assert np.trace(twice[:60, :60]) == 2 * 36**2 * 36
    assert np.trace(twice[60:, 60:]) == 2 * 36**2 * 24
    # Match all orthogonal +1 directions exactly, including their signs.
    (w, _, _, cuts), _, _ = f.e.m.sector(12)
    supports = []
    for n in (2, 1):
        rows = f.split_rows(w, cuts, n)
        for group in f.orbits(w, rows):
            supports.append([words.index(f.spelling(w[i])) for i in group])
    expected = np.zeros_like(s)
    for ids in supports:
        expected[np.ix_(ids, ids)] += 2 * 36**2 // len(ids)
    np.testing.assert_array_equal(twice, expected)
    # Separately check the coefficients which the receiver uses.
    bank = f.extra(w, cuts)
    assert bank.shape == (83160, 20)
    np.testing.assert_allclose(bank.T @ bank, np.eye(20), rtol=0, atol=5e-16)
    assert not bank[(w[:, 5] == 0) & (w[:, 6] == 0)].any()
    for j, column in enumerate(SAVED["extra_columns"]):
        support = np.flatnonzero(bank[:, j])
        assert [f.spelling(w[i]) for i in support] == column
        assert (bank[support, j] == 1 / np.sqrt(len(support))).all()
        assert [words.index(v) for v in column] in supports

    # A whole-swap mean is at most one. On the admissible support the
    # first link additionally has no positive eigenvalue.
    left, middle, right = (swap(words, names, k) for k in (0, 4, 8))
    keep = np.flatnonzero(twice.diagonal())
    sub = left[np.ix_(keep, keep)]
    np.testing.assert_array_equal(sub, np.diag(sub.diagonal()))
    assert set(sub.diagonal()) == {-36, 0}
    for case in ("both", "one"):
        x = np.array([int(v in SAVED[case]["equal_amplitude_example"]) for v in words])
        assert x.sum() == 6 and x[:60].sum() == (6 if case == "both" else 0)
        for m in (s, middle, right):
            np.testing.assert_array_equal(m @ x, 36 * x)
        assert x @ left @ x == 0
        reversed_sign = x * np.array(
            [1 if word[7:11] == "CCLC" else -1 for word in words]
        )
        np.testing.assert_array_equal(s @ reversed_sign, 36 * reversed_sign)
        np.testing.assert_array_equal(middle @ reversed_sign, 36 * reversed_sign)
        np.testing.assert_array_equal(right @ reversed_sign, -36 * reversed_sign)
        assert reversed_sign @ left @ reversed_sign == 0
