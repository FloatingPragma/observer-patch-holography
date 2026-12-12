import json
from itertools import product

import numpy as np
import pytest

from . import measure as m


def inputs():
    source = json.loads((m.apparatus.HERE / "readings.json").read_text())["source"]
    return m.apparatus.branches(source)


def test_unordered_shares_and_false_average():
    groups, _, _ = inputs()
    for x in [-4.2, -3, -1, 0, 0.25, 0.5, 0.6, 1, 3, 4]:
        fw = np.array([x, 1 - x])
        pooled, separate = m.report(groups, fw, -fw, phase=m.ANGLE)
        m.close(separate, (1 + np.cos(m.ANGLE * fw[::-1])) / 2)
        assert np.isclose(pooled, 0.625) == (x % 3 in (0, 1))
    # Pooling *different* pairs is unsafe. x=2 and x=1/2 give .25 and .75.
    readings = [
        m.report(groups, np.array([x, 1 - x]), -np.array([x, 1 - x]), phase=m.ANGLE)[0]
        for x in (2, 0.5)
    ]
    m.close(np.dot(readings, [0.25, 0.75]), 0.625)


def test_ordered_indices_and_six_turn_blindness():
    _, gates, _ = m.apparatus.pulses()
    ports = gates[1::2]
    words = m.words(ports, 4)
    for a, b, c, d in product((0, 3, 6, 10), repeat=4):
        m.close(
            words[((a * 12 + b) * 12 + c) * 12 + d],
            ports[d] @ ports[c] @ ports[b] @ ports[a],
        )
    triples = m.words(ports, 3)
    # All 12^6 words by pairs of triples. Trace(AB)=sum A_ij B_ji.
    for block in np.array_split(triples, 16):
        m.close(np.einsum("aij,bji->ab", block, triples).real, 0)


def test_detector_under_changed_writes():
    groups, fw, bw = inputs()
    _, gates, _ = m.apparatus.pulses()
    turns = m.words(gates[1::2], 4)
    registered = m.report(groups, fw, bw, turns)
    for other in [
        np.array([1, 2]),
        np.array([1.5, 1.5]),
        np.array([-np.pi, 3 + np.pi]),
    ]:
        m.close(m.report(groups, other, -other, turns)[1], registered[1])
    result = m.compare(groups, 3, fw, turns)["comparisons"]
    assert [r["matching_words_both_reports"] for r in result.values()] == [
        0,
        0,
        0,
        276,
        0,
    ]
    with pytest.raises(ValueError):
        m.compare(groups, 0, fw, turns)
    with pytest.raises(AssertionError):
        m.compare(groups, 2, fw, turns)


def test_committed_record_and_reversed_source():
    groups, fw, bw = inputs()
    results, turns = m.character(groups, fw, bw)
    data = json.loads((m.HERE / "returns.json").read_text())
    assert data["material"] == results
    assert data["link"] == m.compare(groups, 3, fw, turns)
    reverse = {4: groups[5], 5: groups[4]}
    m.close(m.report(groups, fw, bw, turns)[0], m.report(reverse, fw, bw, turns)[0])
