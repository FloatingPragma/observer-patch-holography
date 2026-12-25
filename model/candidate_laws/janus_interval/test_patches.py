"""Bounds from overlap, angular likelihoods and two full settlements with a hidden difference."""

import json
from math import sqrt

from ..janus_carry.trial import neighbours
from . import patches, search


def null_space(rows, n):
    pivots = {}
    kernel = [0]
    for i in range(n):
        column = sum((v >> i & 1) << j for j, v in enumerate(rows))
        mask = 1 << i
        while column:
            lead = column.bit_length()
            if lead not in pivots:
                pivots[lead] = column, mask
                break
            c, m = pivots[lead]
            column ^= c
            mask ^= m
        if not column:
            kernel += [v ^ mask for v in kernel]
    return set(kernel)


def test_separated_patches():
    near = neighbours(1)
    patterns = search.responses(near, 11)
    common = null_space(patterns[0], 80)
    assert patches.NULL in common and patches.NULL.bit_count() == 20
    assert len(common) == 4096 and min(v.bit_count() for v in common if v) == 20
    seen = set()
    for centre in (0, 78):
        homes = patches.group(near, centre)
        original = patches.group(near, centre, exchange=False)
        old = null_space([w[i] for w in patterns for i in original], 80)
        assert len(old) == 32768 and min(v.bit_count() for v in old if v) == 5
        assert null_space([w[i] for w in patterns[:9] for i in homes], 80) == common
        assert len(homes) == 40 and not seen.intersection(homes)
        seen.update(homes)
        inside = {centre}
        for _ in range(40):
            inside |= {j for i in inside for j in near[i] if j in homes}
        assert inside == set(homes)

        words = list(patches.profiles(homes, patterns[:9]).values())
        assert len(set(words)) == len(words) == 3241
        rho = sum(sqrt(p*q) for p, q in zip(*search.PATH))
        powers = [rho**k for k in range(361)]
        bound = max(sum(powers[(a ^ b).bit_count()] for b in words if a != b) for a in words)
        assert bound * 2**(1e-10 / 2) < 0.00629


def test_forecast_panel():
    result = patches.collect()
    assert result == json.loads(patches.RECORD.read_text(encoding="utf-8"))
    launches = list(patches.launches(neighbours(1)))
    assert len(launches) == result["count"] == 171
    assert len(set(launches)) == 170
    assert launches[81] == launches[161] == (1 << 0) | (1 << 1)
    for name, count in (("empty", 1), ("single", 80), ("pair", 90)):
        score = result["scores"][name]
        assert sum(score[a+b] for a in "+-x" for b in "+-x") == count
        assert score["unscored"] + score["forecasts"] == count * 160
