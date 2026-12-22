"""First appointments, fair splits and full settlements of the four-home panel."""

from collections import Counter
import gzip
from itertools import product
import json

import numpy as np
import pytest

from . import seats


@pytest.fixture(scope="module")
def runs():
    return dict(seats.load())


def test_input_streams_and_full_digests(runs, latch_archive_replay):
    cases = json.loads(gzip.decompress(seats.BOOK.read_bytes()))["cases"]
    assert list(runs) == list(product((0, 1), repeat=4))
    assert sum(len(hand) for _, _, hand in runs.values()) == 96
    for arm, (_, _, hand) in runs.items():
        stream = seats.source(arm)
        rng = stream(202612929)
        ref = np.random.default_rng(202612929)
        loads = ref.integers(7, size=80)
        assert loads[9] == 3
        if arm[0]:
            loads[9] = 0
        np.testing.assert_array_equal(rng.integers(7, size=80), loads)
        np.testing.assert_array_equal(rng.permutation(80), ref.permutation(80))
        for j in range(len(hand)):
            errors = ref.normal(size=(2, 120))
            if j == 0:
                for edge, flip in zip((63, 7, 61), arm[1:], strict=True):
                    if flip:
                        errors[0, edge], errors[1, edge] = (
                            errors[1, edge],
                            errors[0, edge],
                        )
            np.testing.assert_array_equal(rng.normal(size=(2, 120)), errors)
            np.testing.assert_array_equal(
                rng.normal(size=(42, 4)), ref.normal(size=(42, 4))
            )
        # The same stream may assign different positions to later reads.
        first = [202612929, 638]
        n = np.count_nonzero(hand)
        np.testing.assert_array_equal(
            stream(first).random(n), np.random.default_rng(first).random(n)
        )
        replay = seats.law.simulate(1, 202612929, late=True, source=stream)
        row = cases[seats.fresh.name(arm)]
        assert len(row["seals"]) == 80
        assert seats.packet.full_digest(replay) == row["full"]


def test_first_loads_and_fair_reports(runs):
    combinations = [Counter(), Counter()]
    reports = [Counter(), Counter()]
    for arm, (info, tape, _) in runs.items():
        vacancy = arm[0]
        sites = [37, 9, 11, 8]
        contacts = [63, 7, 61]
        np.testing.assert_array_equal(
            seats.reader.layout(info).pair[contacts], [[9, 11], [9, 37], [8, 11]]
        )
        np.testing.assert_array_equal(
            tape["lab"][0, sites, :2], [[9, 78], [11, 37], [9, 8], [11, 4]]
        )
        words = seats.read.words(info)[0, sites]
        np.testing.assert_array_equal(words[:, 0] // 27, [1, 1 - vacancy, 1, 1])
        np.testing.assert_array_equal(words[:, :-1] // 3 % 3, words[:, 1:] // 27)
        # First test all eight offer signs using actual measurements.
        choices = tuple(map(int, tape["lo"][0, contacts] > tape["hi"][0, contacts]))
        combinations[vacancy][choices] += 1
        ab, ac, db = choices
        # A gets the single if ab=1. C has the higher address in A-C
        # whereas D has the lower address in D-B.
        c, d = int(words[0, 0]), int(words[3, 0])
        expected = (40, 40)
        if vacancy:
            expected = (40, 30 if db else 28) if ab else (28 if ac else 30, 40)
        assert (c, d) == expected
        reports[vacancy][c, d] += 1
    assert combinations == [Counter(product((0, 1), repeat=3))] * 2
    assert reports == [
        {(40, 40): 8},
        {(30, 40): 2, (28, 40): 2, (40, 30): 2, (40, 28): 2},
    ]
