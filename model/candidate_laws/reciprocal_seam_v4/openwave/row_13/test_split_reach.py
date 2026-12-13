"""Check support independently of amplitudes and certify the six-input bounds."""

import json
from pathlib import Path

import numpy as np

from . import split_reach as s


DATA = json.loads(Path(s.__file__).with_suffix(".json").read_bytes())


def test_replay_and_bounds():
    s.verify(s.read(), DATA)
    for age, floors in (("52", [631780, 7050, 69260]), ("64", [653250, 9370, 85100])):
        bank = DATA["trillionths"][age]
        for key, floor in zip(("centre", "lower", "outer"), floors, strict=True):
            s.e.certify(bank[key], floor * 10**6)
    middle, outer = DATA["controls"]
    assert middle["start"] == 47 and 0.3746 < middle["centre"] < 0.3747
    assert outer["start"] == 39 and 0.00629 < outer["lower"] < 0.00630
    assert middle["outer"] == 0 and outer["outer"] == outer["lower"]


def test_all_neutral_halves():
    # Exhaust all placements, including neutral halves without a vacancy on
    # one side. A local stay or exchange overcounts each possible transfer.
    words, stride, codes, cuts = s.e.m.sector(12)[0]
    neutral = cuts[:, 5] == 0
    for part in (words[neutral, :6], words[neutral, 6:]):
        assert np.all((part == 1).sum(1) == 3)
        assert np.all((part == 5).sum(1) == 1)
    # Last visit is bond 5 only. Either middle order gives the same outside cuts.
    a, b = cuts[:, 4], cuts[:, 6]
    assert DATA["layers"][-1] == [5]
    yes = ~np.isin(a, [-1, 0, 3]) | ~np.isin(b, [1, 0, -3])
    # Even knowing both middle reports cannot exclude an extra possible
    # neutral predecessor by this label-support argument.
    np.testing.assert_array_equal(yes, (cuts[:, 5] != 0) & (a + b - cuts[:, 5] != 0))
    # Backtrack both sharp answers through every allowed stay or exchange.
    # Every split checkpoint within its window has zero routes to success.
    both = (words[:, 10:] == 5).all(1)
    for age in range(14):
        if age <= 4:
            assert not yes[neutral].any()
        if age == 5:
            assert yes[neutral].any()
            assert not yes[neutral & (words[:, 5] == 0) & (words[:, 6] == 0)].any()
        if age <= 12:
            assert not both[(words[:, 6:] == 5).sum(1) == 1].any()
        else:
            assert both[neutral].any()
        for j in DATA["layers"][(51 - age) % 4]:
            moved = codes + (words[:, j + 1].astype(int) - words[:, j]) * int(
                stride[j] - stride[j + 1]
            )
            swap = codes.searchsorted(moved)
            np.testing.assert_array_equal(codes[swap], moved)
            yes |= yes[swap]
            both |= both[swap]


def test_backwards_contacts_and_colours():
    # Keep counts at which another holder can enter the last pair's past.
    for stop in (52, 64):
        reached = {10, 11}
        steps = []
        for t in range(stop, stop - 13, -1):
            for j in DATA["layers"][(t - 1) % 4]:
                if (j in reached) != (j + 1 in reached):
                    reached.update((j, j + 1))
                    steps.append((stop - t, min(reached)))
        assert steps == [(2, 9), (3, 8), (6, 7), (9, 6), (12, 5)]
    # On the right determinant all exchanges between its three positive
    # ranks act by a minus sign. The even channel genuinely exists outside it.
    swaps, v = s.e.projection()
    for op in swaps[3:]:
        assert np.linalg.norm(op @ v + v) < 1e-13
    even = (np.eye(5) + swaps[-1]) / 2
    assert abs(np.trace(even) - 2) < 1e-13
    assert np.linalg.norm(even @ even - even) < 1e-13
