"""Bounds on the number of readers, sharp failures and independent angle checks."""

import json
from math import sqrt

from ...janus_carry.trial import neighbours
from .. import search
from ..test_patches import null_space
from . import angular, ordinary, passive, reader


def test_sizes_and_witness():
    for level, dimension in enumerate((6, 12)):
        near = neighbours(level)
        n = len(near)
        rows = search.responses(near, 1)[0]
        kernel = null_space(rows, n)
        assert len(kernel) == 1 << dimension
        for direct, sides in ((False, passive.OWN[level]), (True, passive.DIRECT[level])):
            for group in sides:
                assert len(group) * (3 if direct else 1) == dimension
                for missing in group:
                    watch = set(group) - {missing}
                    if direct:
                        watch |= {j for i in watch for j in near[i]}
                    mask = sum(1 << i for i in watch)
                    assert any(k and not mask & k for k in kernel)
        group = passive.DIRECT[level][0][:-1]
        x, k = passive.ambiguity(near, group)
        assert k == min(v for v in kernel if v and not any(rows[h] & v for h in group))
        assert all((row & x).bit_count() % 2 == (k >> h & 1) for h, row in enumerate(rows))


def test_profiles_beyond_the_visible_set():
    for level in (0, 1):
        near = neighbours(level)
        n = len(near)
        rows = search.responses(near, 1)[0]
        for x in range(n):
            k = sum(((row >> x) & 1) << h for h, row in enumerate(rows))
            relative = reader.trace(near, k, None, 0)[:(6, 10)[level]]
            for group in passive.DIRECT[level]:
                watched = {i for h in group for i in (h, *near[h])}
                given = {i: [row[i] for row in relative] for i in watched}
                assert passive.expand(near, given) == k


def test_free_releases():
    results = ordinary.collect()
    assert results == json.loads(ordinary.RECORD.read_text(encoding="utf-8"))
    for panel in results:
        stats = panel["counts"]
        assert stats["new_products"] == stats["new_questions"] == 0
        assert stats["immediate_products"] > 0 and stats["immediate_questions"] > 0
    assert results[1]["counts"]["last_outside"] == 768


def test_terminal_angles():
    results = angular.collect()
    assert results == json.loads(angular.RECORD.read_text(encoding="utf-8"))
    estimates = list(angular.estimates(results["groups"]))
    for label, item in results["resolution"].items():
        assert item["first_opposite"] == item["second_opposite"] == 0
        assert results["groups"][label]["opposite"] > 0
    assert estimates[0][1] + estimates[1][1] == 96*48
    for label, n, value, error in estimates:
        target = {"short": 1/4, "long": 1/16}.get(label, 3/32)
        assert abs(value - target) <= error
        if label in ("immediate", "frozen"):
            tally = results["groups"][label]
            actual = 0
            for key, count in tally.items():
                policy, angle = key.split("_")
                sign = 1 if policy == "short" else -1
                score = {"same": 1, "opposite": -1, "acute": 1/sqrt(5), "obtuse": -1/sqrt(5)}
                actual += count*sign*(score[angle]-5/32)
            assert abs(actual/n - value) < 1e-12
            assert value-error > -3/32
