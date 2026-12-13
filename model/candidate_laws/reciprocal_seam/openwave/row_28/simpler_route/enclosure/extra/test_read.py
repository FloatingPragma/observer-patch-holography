"""Independent controls on a cubic graph and small deterministic detectors."""

from fractions import Fraction as Q
from functools import cache
from itertools import product
import json
from math import log
from pathlib import Path

import numpy as np

from . import read as a


def test_payment_for_every_matching():
    # A cube with two sibling centres, 0 and 7. Enumerate every possible load word.
    links = [[i ^ d for d in (1, 2, 4)] for i in range(8)]
    incident = missing = centers = 0
    for word in product(range(3), repeat=8):
        edges = [[j for j in links[i] if abs(word[i] - word[j]) == 2] for i in range(8)]
        active = sum(bool(e) for e in edges)
        forced = sum(
            max(0, sum(edges[j] == [i] for j in e) - 1) for i, e in enumerate(edges)
        )

        @cache
        def matching(mask):
            if not mask:
                return 0
            i = mask.bit_length() - 1
            tail = mask ^ (1 << i)
            return max(
                [matching(tail)]
                + [1 + matching(tail ^ (1 << j)) for j in edges[i] if tail >> j & 1]
            )

        assert 2 * matching(255) + forced <= active
        weight = 5 ** word.count(1)
        incident += weight * active
        missing += weight * forced
        centers += weight * (bool(edges[0]) + bool(edges[7]))
    assert Q(incident, 8 * 7**8) == Q(254, 2401)
    assert Q(incident - missing, 16 * 7**8) < a.geometry()[0]
    assert Q(centers, 8 * 7**8) < a.geometry()[1]


def test_rounding():
    for u, v in product((1, 2, a.D // 3, a.D, a.D + 2), repeat=2):
        z = a.term(u, v) // u
        assert z**64 * v >= u * a.D**64


def test_adaptive_detector():
    # Four deterministic trials. One setting asks which half. Each other
    # setting singles out one alternative from its designated half.
    probes = [[0, 0, 0], [0, 1, 0], [1, 0, 0], [1, 0, 1]]
    channel = np.zeros((1, 4, 3, 2))
    channel[0, :, :, 0] = probes
    assert len({(p[0], p[p[0] + 1]) for p in probes}) == 4
    assert (
        max(len({(p[i], p[j]) for p in probes}) for i, j in product(range(3), repeat=2))
        == 3
    )

    def check(sample):
        return Q(int(a.pair(sample)[0]), a.D**4) ** 64

    assert 4 <= check(channel) < Q("4.1")
    assert 1 <= check(channel * 0) < Q("1.00001")
    # Changing the chosen trial between reads pays another count label.
    labels = set(a.c.COUNTS)
    assert len({(x, x) for x in labels}) == 4
    assert len(set(product(labels, repeat=2))) == 16


def test_receipt():
    saved = json.loads(Path(__file__).with_name("record.json").read_bytes())
    assert a.read() == saved
    p = saved["target_nats_per_owner"]
    k, i = map(float, a.geometry())
    assert k < 0.0486 and i < 0.02646
    for copies, r in saved["factors_and_nats_per_owner_upper_by_matched_reads"].items():
        h, f, d = r["held"], r["through_formation"], r["different_route"]
        direct = (0.25 - k) * log(h) + (k - i) * log(d) + i * log(f)
        assert direct < r["fixed_sign"] < direct + 1e-6 < p
        assert direct + k * log(2) < r["selectable_sign"] < direct + k * log(2) + 1e-6
        if copies == "2":
            assert r["selectable_sign"] < p - 0.000773
            # Classifying all formed routes as birth routes loses the exclusion.
            assert (0.25 - k) * log(h) + k * log(2 * f) > p
        else:
            assert r["selectable_sign"] > p > r["independent_nominees_selectable_sign"]
