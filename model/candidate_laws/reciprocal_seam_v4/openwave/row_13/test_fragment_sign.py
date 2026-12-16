"""Independent subset and four-site checks of fragment_sign."""

from fractions import Fraction as F
from itertools import combinations
import json

import numpy as np

from . import fragment_sign as fs


def test_every_sweep_age():
    doc = fs.report()
    assert doc == json.loads(fs.OUT.read_text())
    assert doc["patterns"] == 256 * 444
    assert doc["remaining_post_A"][-2:] == [23, 0]
    assert doc["first_stop"] == 3 and len(doc["weights"]) == 37
    assert F(doc["randomized_floor"]) > F(1, 216854)
    assert F(doc["mean_floor"]) > F(1, 309932)
    assert (1 - 1 / 216854) ** 1_000_000 < 0.01
    for d, cost in enumerate(fs.COST[1:], 1):
        assert F(int(cost), 2) * (1 - F(5, 7) ** d) >= 1


def test_direct_subsets_and_held_door():
    # Plain tuple grouping, independent of the bit encoding.
    sites, phases = fs.guide.route()
    assert sites[445:447] == [1557806145, 1557806147] and phases[445] == 2
    for held in (False, True):
        ph = phases[442:]
        if held:
            ph[3] = -1
        pos, tabs = fs.groups(ph)
        words = list(map(tuple, pos.tolist()))
        assert sorted(words) == [
            x
            for x in combinations(range(14), 9)
            if all(b - a <= 2 for a, b in zip(x, x[1:]))
        ]
        age, rule, fixed = fs.eliminate(tabs)
        trace, _ = fs.guide.eliminate(words, ph, 22)
        for r, rules in enumerate(trace, 1):
            assert set(rules) == set(zip(*np.nonzero(age == r), strict=True))
        for i, (idx, turn, mask, outside) in enumerate(tabs):
            active = {j for j, p in enumerate(ph) if p == i}
            for mixed, group in fs.guide.blocks(words, active):
                block = idx[group[0]]
                assert set(np.flatnonzero(idx == block)) == set(group)
                assert outside[block] == (len(group) < 2 ** len(mixed))
                for a in group:
                    assert int(mask[a]).bit_count() == len(mixed)
                    for p, sign in ((i, 1), ((i + 1) % 7, -1)):
                        if sign * rule[p, a] <= 2:
                            continue
                        live = [
                            k
                            for k in group
                            if max(age[i, k], age[(i + 1) % 7, k]) >= age[p, a]
                        ]
                        assert fixed[p, a] and all(
                            (turn[k] ^ turn[a]) & fixed[p, a] == 0 for k in live
                        )
        if held:
            # The ten patterns behind the shut doorway form a closed set.
            trapped = pos[:, 0] >= 4
            assert np.sum(trapped) == 10 and np.all(age[:, trapped] == 99)


def test_cross_copy_signs():
    # Target and uniformly relabelled spare, in basis 00,0U,U0,UU.
    # A single fixed charged layout suffices by conditioning.
    a, b = F(2, 449), F(2, 449 * 448)
    ref = np.diag([1 - 2 * a + b, a - b, a - b, b])
    ref[1, 2] = ref[2, 1] = b
    half = F(1, 2)
    swap = np.eye(4, dtype=int)[[0, 2, 1, 3]]
    odd = (np.eye(4, dtype=int) - swap) * half
    hits = []
    for v in ([1, 0, 0, 0], [0, 0, 0, 1], [0, 1, 1, 0], [0, 1, -1, 0], [0, 3, 4, 0]):
        rho = np.outer(v, v) * F(1, sum(x * x for x in v))
        product = np.kron(rho, ref).reshape((2,) * 8)
        # Bring the two cross-guide pairs together.
        pairs = product.transpose(0, 2, 1, 3, 4, 6, 5, 7).reshape(16, 16)

        def read(left, right):
            return np.trace(pairs @ np.kron(left, right))

        one = np.eye(4, dtype=int)
        x = fs.single(read(odd, one), 2)
        y = fs.single(read(one, odd), 2)
        assert x == rho[2, 2] + rho[3, 3] and y == rho[1, 1] + rho[3, 3]
        d = read(odd, odd)
        internal = np.trace(odd @ rho)
        assert fs.double(d, internal, x + y) == rho[3, 3]
        hits.append(fs.double(d, 0, x + y))
    assert hits[2] - hits[3] == F(1, 49393)
    for occupied in (0, 1):
        occ = F(1, 448)
        assert fs.single((1 - occ if occupied else occ) * half, 1) == occupied


def test_bounded_score_for_one_cross_and_one_internal_trial():
    # Drop positive/negative contributions separately over any candidate pairs.
    a, b = F(2, 449), F(2, 449 * 448)
    gain = 1 - 4 * a + 2 * b
    assert b * 449 * 448 == 2
    low = (-1 - (a - b) * 448 * 4 * fs.single(1, 2)) / gain
    high = (4 * 6 - (a - b) * 448 * 449 * fs.single(0, 2) + 2) / gain
    assert -18 < low < high < 32
