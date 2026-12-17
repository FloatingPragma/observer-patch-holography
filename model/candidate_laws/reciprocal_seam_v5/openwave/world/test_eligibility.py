"""Exact public history checks, minimality witnesses and a pooling control."""

from collections import Counter
from fractions import Fraction

from . import eligibility as e


def test_registered_questions_and_public_counts():
    reg = e.stress.panel()
    names, edges, _ = reg
    assert [(names[edges[k][0]], names[edges[k][1]]) for k in (4, 7, 9, 10, 11)] == [
        (790, 1113),
        (785, 787),
        (1106, 1107),
        (1118, 1119),
        (790, 796),
    ]
    public = e.histories(reg)
    counts = Counter(f for f, _, _ in public)
    masses = Counter()
    for (field, _, _), weight in public.items():
        masses[field] += weight
        z = e.classify(field)
        if z:
            assert counts[field] == z + 1 - int(field[11] != 0)
            assert weight > 0
    for (field, _, _), weight in public.items():
        if e.classify(field):
            assert counts[field] * weight == masses[field]
    assert len(counts) == 432
    assert len(public) == 1150 and sum(public.values()) == 16384


def test_adaptive_worst_case_on_one_supported_word():
    weights = e.groups(e.stress.panel())
    reference = [0] * 16
    reference[4], reference[15] = 3, -3

    def masses(word):
        return tuple(weights.get(e.partner(tuple(word), j), 0) for j in (0, 1))

    assert masses(reference) == (32, 24)
    for k, value, expected in (
        (4, 0, (56, 0)),
        (7, 4, (24, 16)),
        (9, 3, (24, 16)),
        (10, 4, (48, 32)),
    ):
        changed = reference.copy()
        changed[k] = value
        assert masses(changed) == expected
        assert e.classify(changed) != e.classify(reference)


def test_coarsened_rates_and_unpaired_contamination():
    out = e.report()
    assert out["pairs"] == [41, 43, 14]
    assert out["unpaired"] == 236
    assert out["words"] == 2 * sum(out["pairs"]) + out["unpaired"]
    assert out["weights_by_z"] == [[12416, 0], [768, 384], [1152, 768], [512, 384]]
    for z, (x, y) in enumerate(out["weights_by_z"][1:], 1):
        assert Fraction(x, y) == Fraction(z + 1, z)
    assert out["three_zeros_without_guard"] == [4992, 384]
    assert Fraction(*out["three_zeros_without_guard"]) == 13
