"""Check the native exchange, the full symmetric sector and terminal signs."""

from itertools import pairwise, product
from math import comb

import numpy as np

from ...dynamics import Sector
from ...runner import check
from . import polarized as p

SAVED = p.json.loads(p.Path(p.__file__).with_name("polarized.json").read_bytes())


def test_replay_and_stops():
    check(p.read(), SAVED)
    assert SAVED["held_lowers"] == 68 and SAVED["held_colours"] == 4
    expected = [0.9991074882127537, 0.9983071941826962, 0.0027336586102781483]
    for trial, value in zip(SAVED["collisions"], expected, strict=True):
        assert abs(trial["compact_and_far"] - value) < 1e-11
        assert abs(trial["copied_and_correct_and_compact_and_far"] - value / 2) < 1e-11


def test_common_colour_rotation():
    # Each native two-colour orbit gives the corresponding ordinary swap.
    words = list(product((1, 2, 3), repeat=2))
    swap = np.zeros((9, 9))
    for i, (a, b) in enumerate(words):
        trial = Sector([(1, 2)], {1: a, 2: b}, [0])
        assert set(trial.fluxes) == {(0,)}
        j = words.index(trial.words[trial.swaps[0, 0]])
        swap[j, i] = 1
    rng = np.random.default_rng(13)
    q, _ = np.linalg.qr(rng.normal(size=(3, 3)) + 1j * rng.normal(size=(3, 3)))
    q[:, 0] /= np.linalg.det(q)
    turn = np.kron(q, q)
    np.testing.assert_allclose(turn @ swap, swap @ turn, atol=1e-14)
    # Different private labels need not be spectators of a collision.
    odd = np.zeros(9)
    odd[words.index((2, 3))] = 1
    odd[words.index((3, 2))] = -1
    np.testing.assert_array_equal(swap @ odd, -odd)


def test_symmetric_payload_exactly():
    # On six holders compare every placement, marker count and symmetric
    # internal basis vector. This includes every adjacency and idle case.
    chart = p.step.wire()
    sites = chart["holders"][:6]
    links = list(pairwise(sites))
    edges = [links[j] for j in sorted(range(5), key=chart["priorities"].__getitem__)]
    for k in (1, 2, 3):
        bare = Sector(edges, {j: 4 * int(i < k) for i, j in enumerate(sites)}, [0] * 5)
        for blue in range(k + 1):
            labels = [3] * blue + [2] * (k - blue) + [1] * (6 - k)
            live = Sector(edges, dict(zip(sites, labels, strict=True)), [0] * 5)
            embed = np.zeros((len(live.words), len(bare.words)), int)
            for i, w in enumerate(live.words):
                z = tuple(4 * int(a != 1) for a in w)
                embed[i, bare.words.index(z)] = 1
            np.testing.assert_array_equal(
                embed.T @ embed, comb(k, blue) * np.eye(len(bare.words))
            )
            assert not np.any(live.electric)
            for a, b in zip(live.swaps, bare.swaps, strict=True):
                np.testing.assert_array_equal(embed[a], embed[:, b])


def test_reports_distinguish_a_private_copy():
    for case in SAVED["colour"]:
        k = case["markers"]
        words = np.arange(2**k)
        parity = np.array([int(i).bit_count() % 2 for i in words])
        for j, row in enumerate(case["x_words"]):
            correct = j * (2**k - 1)
            assert row["product"][correct] == 1
            assert row["copied_parity"][correct] == 0.5
            assert row["copied_parity"][-1 - correct] == 0.5
            for key, good in (("encoded", 1), ("copied_colour", 0.5)):
                z = np.asarray(row[key])
                assert z[parity == j].sum() == good
                assert z.sum() == 1
                if k >= 2:
                    for i in range(k):
                        assert z[words & (1 << i) != 0].sum() == 0.5
