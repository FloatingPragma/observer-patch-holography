"""Algebraic power checks plus comparisons on the registered sealed packets."""

from itertools import product
import json
from pathlib import Path

import numpy as np
import pytest

from . import local


@pytest.mark.parametrize("charge", [-1, 1])
@pytest.mark.parametrize("sign", [-1, 1])
def test_algebraic_inversion(charge, sign):
    # Synthetic real inequalities only. No synthetic row is used in the data.
    if sign == -1:
        c = (1.25, 0.25, -2.0)
        target = 1
    else:
        c = (0.75, -0.25, -2.0)
        target = 0
    d = local.Detector(
        0, 1 + charge, (1, 2, 3), tuple(charge * x for x in c), (2, 1, 3)
    )
    rows, guesses = local.freeze(d)
    assert guesses[target] == sign
    assert not any(all(h == 0 for _, h in row) for row in rows)


def test_ties_and_nondetection():
    d = local.Detector(10, 0, (4, 8, 11), (0.5, 0.5, 0.5), (4, 8, 11))
    assert local.ranked(d, ((0, 0),) * 3) == d.first
    assert local.freeze(d)[1] == [None] * 3
    with pytest.raises(ValueError):
        local.freeze(local.Detector(10, 1, d.first, d.closing, d.second))


def test_sealed_results():
    expected = json.loads(Path(__file__).with_name("local.json").read_bytes())
    assert json.loads(json.dumps(local.report())) == expected


def test_independent_peer_order():
    from .packet import load

    for _, info, tape, hand in load():
        if info["passes"] < 2:
            continue
        words = local.sphere._codes(info)
        loads = words[:, 2].astype(int) // 3 % 3
        slots = local.memory.chart(info)[2]
        for b in np.flatnonzero(loads != 1).tolist():
            peers = tape["lab"][:2, b]
            edges = dict(zip(info["neighbors"][b], slots[b], strict=True))
            detector = local.view(b, int(loads[b]), peers, tape["close"][0], edges)
            rows, calls = local.freeze(detector)
            # Independently check each ordered comparison. Use the lower
            # address convention and the ballot ranks for ties.
            fits = []
            for choice in product(local.OPTIONS, repeat=3):
                scores = {}
                for i, j in enumerate(detector.first):
                    y, h = choice[i]
                    delta = loads[b] - y if b < j else y - loads[b]
                    priority = (
                        delta * tape["close"][0, edges[j]] - abs(delta) * (1 + h) / 2
                    )
                    scores[j] = (priority, info["ballots"][j])
                a, c, e = detector.second
                if scores[a] > scores[c] > scores[e]:
                    fits.append(choice)
            assert rows == fits
            for j, guess in zip(detector.first, calls, strict=True):
                if guess is not None:
                    assert guess == hand[0, j]


def test_posthoc_bit_reductions():
    result = local.report()["cases"]
    for key, sign, thread in [("1990003", 1, False), ("1990006", -1, True)]:
        row = result[key]["posthoc"]["one_bit"]
        assert row["prediction"] == row["observed"] == sign
        assert row["thread_possible"] == thread
        detector = local.Detector(**row["detector"])
        assert local.freeze(detector)[1][detector.first.index(row["sender"])] is None
        with pytest.raises(ValueError):
            local.one_bit(
                detector, row["sender"], row["sender"], row["field"], row["value"]
            )
