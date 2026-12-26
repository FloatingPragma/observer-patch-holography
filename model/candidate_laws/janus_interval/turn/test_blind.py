"""Cross-check the bound arithmetic and the decisions made without either label."""

from itertools import combinations
import json

import numpy as np

from . import angles, blind, shared


def test_cycle_bound():
    near = shared.neighbours(1)
    links = [blind.partners(near, x) for x in shared.openings(near)]
    assert len(links) == 6
    assert {blind.cycles(a, b) for a, b in combinations(links, 2)} == {
        (1,)*8 + (6, 6, 10, 10)}
    assert all(blind.cycles(a, a) == (1,)*40 for a in links)
    assert 11*blind.UNIT**2 + blind.UNIT < 2**63
    for t in range(1, 12):
        for common in (False, True):
            true = np.sqrt(np.array(angles.table(t, common)))
            errors = blind.upper_matrix(t, common).flatten()/blind.UNIT - true
            assert np.min(errors) >= -1e-14 and np.max(errors) < 3/blind.UNIT
    # Compare upper bounds in millionths. At one both are uninformative.
    assert all(blind.bound(near, 1, common, 96) == 10**6 for common in (False, True))
    assert [blind.bound(near, age, mode == "shared", 96)
            for _, _, mode, age in blind.PANELS] == [5479, 18096, 1864, 880]


def test_blind():
    result = blind.collect()
    assert result == json.loads(blind.RECORD.read_text(encoding="utf-8"))
    for entry, (seed, index, mode, age) in zip(result["panels"], blind.PANELS, strict=True):
        assert entry["first"] == seed
        expected = index if mode == "shared" else 6
        assert entry["late"][:2] == [expected, age]
        assert entry["early"][:2] in ([None, None], [expected, 1])
    assert sum(entry["early"][0] is None for entry in result["panels"]) == 2
