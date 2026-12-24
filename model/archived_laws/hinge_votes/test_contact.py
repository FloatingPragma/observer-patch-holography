"""Cross-contact comparisons and uniform error checks for the single-lane reader."""

import json
from itertools import combinations, product
from pathlib import Path
import numpy as np
from flint import fmpq as Q
import pytest
from . import contact, single


def replay(name, results):
    if results != json.loads(Path(__file__).with_name(name).read_text()):
        pytest.fail("Changed Hinge Votes contact comparison")
    return [c for result in results for c in result["contacts"]]


def test_two_contacts():
    data = contact.survey()
    records = replay("contacts.json", data)
    assert sum("missing" in c for c in records) == 6
    resolved = [c for c in records if "returns" in c]
    assert sum(c["outward"]["later"] + c["inward"]["later"] for c in resolved) == 144
    assert sum(c["returns"] for c in resolved) == 90
    phases = json.loads(Path(__file__).with_name("phases.json").read_text())
    assert [r["sha256"] for r in data[:-1]] == [
        t["sha256"] for run in phases for t in run["trials"]
    ]


def test_single_contact():
    data = single.survey()
    records = replay("single.json", data)
    assert len(records) == 21
    assert sum(c["later"] for c in records) == 291
    assert sum(c["returns"] for c in records) == 177
    assert sum(c["sum_only_ties"] for c in records) == 521
    assert sum(c["sum_only_trials"] for c in records) == 708
    previous = json.loads(Path(__file__).with_name("contacts.json").read_text())
    assert [r["sha256"] for r in data[:-1]] == [r["sha256"] for r in previous]


def test_all_allowed_errors():
    e = single.EPS

    def separate(t, y, r):
        return (1 - 5 * e) * abs(t - y) > e * (2 * r + 5 * (abs(t) + abs(y)))

    for a, b, turn in product((-1, 1), (-1, 1), range(3)):
        u = np.roll(np.array([2, -1, -1], dtype=object), turn)
        v = np.roll(u, 1) - np.roll(u, -1)
        first = (u + 7) * b * Q(1, 3)
        second = (u + 7) * Q(5 - 2 * a * b, 15) - v * Q(2 * b, 15)
        c, d, z, forecasts = single.calibration(first, second, 16)
        assert (a, b) == (c, d) and np.array_equal(u, z)
        for l, A, B in forecasts:
            assert single.squared(A, B, a, b) == 1
        for (l, A, B), (m, C, D) in combinations(forecasts, 2):
            assert separate(l, m, Q(3, 7))
            assert separate(A, C, 2) or separate(B, D, 1)
        for noise in product((-1, 1), repeat=3):
            l, A, B = single.project(np.array(noise) * Q(1), u)
            assert abs(l) <= Q(3, 7) and abs(A) <= 2 and abs(B) <= 1
            assert single.squared(A, B, a, b) <= 25


def test_gain_sign_and_ties():
    assert single.compatible(Q(-1), Q(-1, 2), Q(4), Q(0))
    assert not single.compatible(Q(1), Q(-1, 2), Q(4), Q(0))
    assert single.majority([None, 3, 4]) is None
    with pytest.raises(ValueError, match="Nonunique"):
        contact.match([((1,), 1), ((1,), 2)], [])
    with pytest.raises(ValueError, match="Nonpositive"):
        contact.failures({1: 2, 2: 1, 3: 3})
    assert contact.failures({1: 3, 2: 7, 3: 11, 4: 16}) == [4]


def test_timing_witness_rejects_an_extra_step():
    contact.delay_witness({1: 2, 3: 4}, {2: 3, 4: 5})
    with pytest.raises(ValueError, match="Alternative timing"):
        contact.delay_witness({1: 2, 3: 5}, {2: 3, 4: 5})
