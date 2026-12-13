"""An independent check of both local selections and the two-ended comparison."""

from itertools import combinations
from math import sqrt

import numpy as np
import pytest

from model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge import weak_threshold as t


R = (5-sqrt(5))/2
K = 5-sqrt(10)/2
PRICE = dict(zero=0., line=K, direct=K, vector=R)


def test_two_fresh_blanks_and_complete_coins():
    assert t.services() == (1/8, 1/4) and t.services(t.bias()) == (1/8, 0)
    # Staging puts each indicated logical slot at the single physical gateway.
    choices = list(combinations(range(12), 6))
    for pattern in ((1, 0, 0), (0, 1, 1)):
        mask = [tuple(int(i in d) for i in (2, 8, 0)) for d in choices]
        assert mask.count(pattern) == 126
        assert sum(a[:2] == pattern[:2] for a in mask) == 252
    h = (1+1/sqrt(5))/48
    expected = dict(zero=3/22/660, direct=3/22*(1-3/sqrt(10))/220,
                    vector=3/11*h*121/1920, line=3/11*h*11/384*(1+7*sqrt(2)/10))
    for label, probability in expected.items():
        rate, v = t.arm(label)
        assert abs(rate-probability) < 1e-16
        assert abs(v@v-1) < 1e-14
        assert np.linalg.norm(t.generator()@v-PRICE[label]*v) < 1e-13
    assert abs(t.yield_pair("zero", "zero")-1/187404800) < 1e-22
    # The intermediate singlet cannot produce the quartet.
    assert abs(t.arm("zero")[1]@t.p.issued(0, t.z.intermediate()[0])) < 1e-16


def test_second_voltage_probe_uses_only_changes():
    # Each second link starts at -12 instead of the original meter's -6.
    for stock in t.meter.LABELS:
        for peer in (0, 6):
            def laws(f):
                comparisons = (*t.z.repair_terms(stock, peer, f),
                               t.meter.swap_term(stock, peer, f))
                return [(r.left, r.right, r.collar, r.flux-f, r.amplitude) for r in comparisons]

            assert laws(-12) == laws(-6)


def test_complementary_weak_columns_and_dressed_sign():
    # A and H begin with opposite U,L assignments at logical positions 8 and 2.
    proj = t.z.slow_projector()
    r = proj[:, t.w.ob.WORDS.index((8, 2))]
    s = proj[:, t.w.ob.WORDS.index((2, 8))]
    np.testing.assert_allclose(r, -s, atol=1e-15)
    c = t.arm("line")[1]
    # At fixed positions, raising one of the two L's adds the amplitudes
    # from the other two minority placements. The result is the negative
    # of the column with opposite weak labels at unchanged positions.
    order = np.argsort([sum(2**i for i in word) for word in t.w.WORDS])
    triples = c[order].reshape(-1, 3)
    np.testing.assert_allclose(triples@(np.ones((3, 3))-np.eye(3)), -triples, atol=1e-14)
    # Flip all six singles via three transpositions between ordered U and L slots.
    # Check every placement among these slots. The inverse uses the same pairs.
    for left in combinations(range(6), 3):
        slots = [4 if i in left else 5 for i in range(6)]
        if slots[:3].count(4) not in (1, 2):
            continue

        def matches():
            return {tuple(sorted(pair)) for pair in zip(
                [i for i, x in enumerate(slots) if x == 4],
                [i for i, x in enumerate(slots) if x == 5], strict=True)}

        edges = matches()
        f = t.bias()*(1 if slots[:3].count(4) == 2 else -1)
        flux = f
        for i, j in sorted(edges):
            if i < 3 <= j:
                step = t.meter.swap_term(slots[i], slots[j], flux)
                flux = step.flux
            slots[i], slots[j] = slots[j], slots[i]
        assert matches() == edges and flux == -f
        assert slots == [5 if i in left else 4 for i in range(6)]


def test_measured_thresholds_and_stopped_clocks():
    result = t.run()
    data = result["data"]
    for a, b in t.PAIRS:
        joint = data[a+"_"+b]
        for kind in ("net", "sum"):
            lo, hi = joint[kind]
            assert lo < PRICE[a]+PRICE[b] < hi
        for label, probe in zip((a, b), joint["arms"], strict=True):
            lo, hi = t.meter.read(probe["counts"])
            assert lo < PRICE[label] < hi
    for name, key, target in [("biased", "cost", 2*K), ("half", "net", K),
                              ("park_A", "net", 0), ("field", "cost", .25)]:
        lo, hi = data[name][key]
        assert lo < target < hi
    with pytest.raises(ValueError, match="No resolved coherence"):
        t.p.price(data["marked"]["counts"], result["clocks"], t.TRIALS)
    with pytest.raises(ValueError, match="Incomplete bank"):
        t.p.price(data["line_line"]["counts"], result["clocks"])
    for key, target in [("coherent", 1.), ("copied", .5)]:
        bank = result[key]
        assert sum(bank["counts"]) == t.TRIALS
        assert abs(bank["minus"]-target) < bank["radius"] < .00024
