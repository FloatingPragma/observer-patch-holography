"""Use the primitive port incidence and direct pulse records to check spectral alias recovery."""

from fractions import Fraction as Q
from math import acos, sqrt

import pytest

from model.candidate_laws.reciprocal_seam.openwave.row_28.layer2_predictions.same_flight import primitive_line as p


def test_three_independent_port_frequencies_and_local_even_unwrapping():
    record = p.result()
    expected = [acos(1-lam/18) for lam in (22-5*sqrt(2),22,22+5*sqrt(2))]
    assert record["primitive_gram"] == [[22,-5,0],[-5,22,-5],[0,-5,22]]
    for field in ("source_phase_nanoradians", "receiver_phase_nanoradians", "receiver_even_unwrapped_nanoradians"):
        stride = 2 if "even" in field else 1
        for theta, (lo, hi) in zip(expected, record[field], strict=True):
            assert lo < theta*stride*1e9 < hi and hi-lo < 200
    assignment = record["dense_matched_even_lines"]
    assert [r["retained_line_index"] for r in assignment] == [2,1,0]
    assert [r["beyond_half_turn"] for r in assignment] == [False, True, True]
    with pytest.raises(ValueError, match="unique retained line"):
        p.unwrap_even([[0, int(3.14e9)]]*3, record["receiver_even_principal_nanoradians"])


def test_returned_physical_stocks_reproduce_two_mark_arrivals():
    _, initial, programs, _, references, _ = p.bench()
    assert len(set(references)) == 3
    assert all(initial[v] == 1 for v in references)
    assert set(references).isdisjoint(v for word in programs.values() for pair in word for v in pair)
    writes, _, far, exact = p.acquire({3:-1,13:1}, 24)
    _, _, unit, impulse = p.acquire({1:1}, 24)
    assert impulse[:2] == [0, Q(25,27)]
    assert writes == [(3,-1),(13,1)]
    assert p.timing.decode_counts(far, unit) == p.timing.decode_arrivals(exact, impulse) == [(4,-1),(14,1)]
    _, _, blank, _ = p.acquire({}, 24)
    assert p.timing.decode_counts(blank, unit) == []
