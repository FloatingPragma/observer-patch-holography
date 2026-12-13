"""Independent counts and full six-double launches for the service comparison."""

from fractions import Fraction
from itertools import combinations, combinations_with_replacement, product
from math import comb, sqrt

import numpy as np
from sympy import Matrix

from model.candidate_laws.reciprocal_seam.electric import repair_terms, swap_term
from model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge import weak_ladder as t

V, U, L, D = t.V, t.U, t.L, t.D


def multiplicity(counts):
    labels = list(combinations_with_replacement(counts, 2))
    rows = {tuple(t.pair(word, *p) for p in labels) for word, _ in t.patterns(counts)}
    return Matrix(list(rows)).rank()


def test_exhaustion_and_spectator_tags():
    copies = []
    for d in range(1, 7):
        counts = t.inventory(d)
        lower = counts.copy()
        lower[U] -= 1
        lower[L] += 1
        copies.append(multiplicity(counts)-(multiplicity(lower) if counts[U] else 0))
    assert copies == [0, 0, 0, 1, 2, 2]
    for d, tag, col in t.COLUMNS.values():
        for word, _ in t.patterns(t.inventory(d)):
            rest = t.tails(word, t.inventory(d))
            placed = list(word)+[x for x, n in rest.items() for _ in range(n)]
            value = 0
            for i, j in combinations(range(12), 2):
                if {placed[i], placed[j]} == {D, V}:
                    p = placed.copy()
                    p[i], p[j] = p[j], p[i]
                    value += col(word)-col(tuple(p[:4]))
            assert value == tag*col(word)
        # Total weak lowering must vanish on the complete fixed-weight output.
        if d < 6:
            counts = t.inventory(d)
            counts[U] -= 1
            counts[L] += 1
            for word, _ in t.patterns(counts):
                total = t.tails(word, counts)[L]*col(word)
                for i, value in enumerate(word):
                    if value == L:
                        total += col(word[:i]+(U,)+word[i+1:])
                assert total == 0


def test_native_amplitudes_and_tagged_branch():
    signed = {}
    for i, j in product((V, U, L, D), repeat=2):
        send = swap_term(j, V, -6)
        for term in repair_terms(i, send.right, send.flux):
            if term.collar is None or term.collar[1] != 2:
                continue
            assert (i, j) == (D, V)
            out = swap_term(send.left, term.right, term.flux)
            assert (out.right, out.flux) == (V, -6)
            signed[term.collar[0], term.left, out.left] = (2*term.amplitude, term.flux)
    assert signed == {(i, x, y): (s, r) for i in (0, 1) for x, y, s, r in
                      ((U, L, 1, -3), (L, U, -1, -6))}
    for word, _ in t.patterns(t.inventory(4)):
        assert t.last(word) == 36*(3*t.pair(word, U, U)-t.pair(word, U, L)+t.pair(word, L, L))
    for label, target in zip(t.COLUMNS, (lambda y: -t.service(y), t.other, lambda y: 0,
                                         t.last, lambda y: 0), strict=True):
        d, _, col = t.COLUMNS[label]
        for word, _ in t.patterns(t.inventory(d-1)):
            a, b = t.histories(word, d-1, col)
            assert a-b == target(word)
    assert [t.norm(d, col) for d, _, col in t.COLUMNS.values()] == [
        1008, 110880, 33264, 6652800, 479001600]
    assert [t.strengths(k) for k in t.COLUMNS] == [
        (33, Fraction(541, 9)), (60, Fraction(980, 9)), (0, Fraction(2000, 27)),
        (72, Fraction(3760, 27)), (0, 120)]


def test_one_service_launch_on_all_words():
    w = t.z.w
    h, c, _ = w.chamber()
    p = (c-(h@c-10*c)/sqrt(10))/60
    basis = np.linalg.eigh(p)[1][:, -4:]
    symmetric = np.zeros((12, 12, 4))
    for pair, row in zip(w.PAIRS, basis, strict=True):
        symmetric[pair] = symmetric[pair[::-1]] = row
    fills = np.asarray(list(combinations(range(12), 6)))
    lower = np.array([sorted(set(range(12))-set(d)) for d in fills])
    g = symmetric[lower[:, :, None], fills[:, None, :]].sum(axis=2)
    f = symmetric[fills[:, :, None], fills[:, None, :]].sum(axis=(1, 2))/2
    j = 9*f[:, None]+5*g
    assert g.shape == (924, 6, 4)
    code = np.column_stack((g.reshape(-1, 4)/sqrt(252), j.reshape(-1, 4)/sqrt(27720)))
    np.testing.assert_allclose(code.T@code, np.eye(8), atol=1e-13)
    # All twelve possible mouths. A fixed final word determines the one successful mouth.
    pulse = np.zeros((2, len(fills), 6))
    for r in repair_terms(V, D, -6):
        if r.left == L:
            assert r.flux == -9 and r.right == U
            pulse[r.collar[0]] = float(r.amplitude)/(12*sqrt(comb(12, 6)))
    masks = (fills[:, 0] == 0) & (fills[:, 1] == 1)
    pulse[:, ~masks] = 0
    actual = (pulse.reshape(2, -1)@code).reshape(2, 2, 4)
    np.testing.assert_allclose(np.sum(actual**2, axis=(0, 2)), list(t.births().values()), atol=1e-15)


def test_control_counts_and_neutral_partner():
    result = t.run()
    for row in result["rows"].values():
        assert row["neutral"] == 1/144
        for key, name in (("current", "current_mark"), ("coherent", "service"),
                          ("slot", "slot_mark"), ("neutral", "neutral")):
            bank = row["banks"][key]
            assert 0 < bank["ready"] < t.SHOTS
            assert abs(bank["hits"]/bank["ready"]-row[name]) <= bank["radius"]
    assert result["rows"]["S"]["banks"]["coherent"]["hits"] == 0
    assert result["rows"]["S"]["banks"]["current"]["hits"] > 0
    assert result["rows"]["R"]["banks"]["coherent"]["hits"] == 0
    assert 0 < result["alternate"][1] < result["alternate"][0] < t.SHOTS
