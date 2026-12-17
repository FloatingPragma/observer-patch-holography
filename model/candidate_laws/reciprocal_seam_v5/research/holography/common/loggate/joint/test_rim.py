"""Audit the rim detector on the full primary, with fresh copies represented by products."""

import json
from collections import Counter
from itertools import product
from math import isclose, log

from . import rim


def test_public_inputs_against_actual_primary():
    source = rim.opening()
    reg, _, _, census, _ = source
    sites = reg["sites"]
    edges = [(sites.index(a), sites.index(b)) for _, a, b in reg["order"]]
    raw = rim.law.primary(census["labels"], edges, [0] * 16)
    tally = Counter()
    for (_, f, tape), amp in raw.items():
        bits = sum(abs(a - b) for _, _, a, b, _ in tape)
        w = rim.Fraction(rim.N, 2**bits)
        assert isclose(abs(amp) ** 2, float(w / rim.N), rel_tol=1e-12)
        loads = tuple(f"{tape[k][2]}{tape[k][3]}" for k in rim.CUT)
        tally[rim.select(f), loads] += w
    assert len(raw) == 1536
    assert tally == rim.record_table(source)[0]


def test_stationarity_and_pair_marginals():
    doc = rim.compare()
    assert doc == json.loads((rim.HERE / "proof.json").read_bytes())
    rows = rim.record_table(rim.opening())[0]
    for key, signed, weight in [("flags", False, 3840), ("signed", True, 512)]:
        right = Counter()
        # Test the opposite copy as the designated record, with no single-arm filter.
        for (a, w), (b, v) in product(rows.items(), repeat=2):
            if rim.pass_gate(a, b, signed):
                right[b[0] if signed else rim.flags(b[0])] += w * v
        assert len(right) == doc[key]["support"] and set(right.values()) == {weight}
        a = [-log(float(rim.Fraction(p))) for *_, p in doc[key]["rows"]]
        q = [n / rim.N for _, n, *_ in doc[key]["rows"]]
        for psi in [q, q[::-1], [1 / len(a)] * len(a)]:
            value = sum(t * (x - log(t)) for t, x in zip(psi, a, strict=True))
            divergence = sum(t * log(t / y) for t, y in zip(psi, q, strict=True))
            assert abs(value + divergence - log(rim.N**2 / weight)) < 1e-12
