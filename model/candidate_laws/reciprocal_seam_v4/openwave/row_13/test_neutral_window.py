"""Independent occupancy and first-visit projection controls."""

import json
from math import comb, hypot, pi, sin, sqrt

import numpy as np

from . import neutral_window as nw


def minimum(scores):
    a, b, x, y = scores
    mean = (a + b) / 2
    return mean - hypot((a - b) / 2, x - mean, y - mean)


def test_both_detectors_and_change():
    recorded = json.loads(nw.OUT.read_bytes())
    fresh = nw.read()
    earlier = json.loads(nw.pair.t.OUT.read_bytes())
    assert fresh["manifest"] == recorded["manifest"] == earlier["manifest"]
    assert fresh["last_with_empty_prefix"] == {
        "225": 752,
        "224": 753,
        "2": 1519,
        "1": 1520,
    }
    assert fresh["holders_443_to_447"] == recorded["holders_443_to_447"]
    assert fresh["unit"] == recorded["unit"] == earlier["unit"] == 10**12
    error = 4e-8 + 2e-5 + 1e-10
    for side, gain, proxy, correction, loss in (
        ("N", 0.0040, 0.0032, 0.0006, 0.0034),
        ("P", 0.0043, 0.0017, 0.0023, 0.0025),
    ):
        for k, q in recorded[side].items():
            np.testing.assert_allclose(fresh[side][k], q, atol=50, rtol=0)
        # Same outermost two transfers on the shorter four-count path.
        np.testing.assert_allclose(
            recorded[side]["direct9"], earlier[side]["free_gap_five"], atol=50, rtol=0
        )
        d = {k: np.array(p) * 1e-12 for k, p in recorded[side].items()}
        direct = d["direct16"] - d["direct9"]
        sign = d["sign16"] - d["sign9"]
        assert minimum(direct) > gain + 2 * error
        assert minimum(sign) > proxy + 2 * error
        assert minimum(direct - sign) > correction + 4 * error
        assert minimum(d["sign16"] - d["direct16"]) > 2 * error
        assert minimum(d["direct16"] - d["flip16"]) > loss + 2 * error
        assert minimum(d["flip16"] - d["direct9"]) < -2 * error
        assert minimum(d["direct16"] - 1.2 * d["direct9"]) > 2.2 * error


def test_three_site_first_response():
    # Pull the projected B9 event back through 444-445 then 445-446.
    # If 446 was neutral, h counts leaked U among 0..443, c the final
    # occupation at 446. If charged, that charge must stay to the right.
    record = json.loads(nw.OUT.read_bytes())
    a, b = (1 - 1j) / 2, (1 + 1j) / 2
    for m, leak in [(1, 2 / 448), (2, (4 - 6 / 448) / 447)]:
        amp = [sqrt((1 - leak) / (m + 1)) * x for x in (1, -2 / 446, 6 / (446 * 445))]
        neutral = 0
        for h in (0, 1):
            for c in range(m):
                u = a * amp[1] + a * b * amp[1 + c] + b * b * amp[h + c]
                neutral += comb(444, h) * comb(m, m - 1 - c) * abs(u) ** 2
        rates = []
        for q in (1, -3):
            w = hypot(pi / 4, (q * q - 6 * (m - 1) * q) / 216)
            rates.append(
                445
                * comb(m + 1, m - 1)
                * amp[1] ** 2
                * (1 - (pi / 4 * sin(w) / w) ** 2)
            )
        d = record["NP"[m - 1]]
        for direct, sign in zip(d["direct9"], d["sign9"], strict=True):
            neutral_weight = 4 * direct * 1e-12 * (m + 1) / m
            conditional = (sign * 1e-12 - neutral_weight * neutral) / (
                1 - neutral_weight
            )
            assert min(rates) - 2e-11 <= conditional <= max(rates) + 2e-11


def test_empty_reference_signs():
    # Exact matrix check. With one known empty per potential U seat the
    # simultaneous odd patterns of size m have effects 2^-m |x><x|.
    from itertools import combinations

    for m in (1, 2):
        active = tuple(combinations(range(4), m))
        full = tuple(combinations(range(8), m))
        embed = np.eye(len(full))[:, [full.index(x) for x in active]]
        for target in active:
            live = embed.copy()
            for k in target:
                swap = {k: k + 4, k + 4: k}
                perm = [
                    full.index(tuple(sorted(swap.get(i, i) for i in x))) for x in full
                ]
                live = (live - live[perm]) / 2
            effect = live.T @ live
            expected = np.zeros_like(effect)
            expected[active.index(target), active.index(target)] = 2 ** (-m)
            np.testing.assert_array_equal(effect, expected)
