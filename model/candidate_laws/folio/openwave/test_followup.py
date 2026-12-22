"""Archive checks and detector controls for the two Folio comparisons."""

from copy import deepcopy
import json
from math import sqrt

import numpy as np
import pytest

from . import balances, forecast, mask_loss, memory, release
from .. import candidate, readings


def test_order_and_names():
    result = json.loads(memory.FILE.read_text())
    assert memory.measure() == result
    assert (result["replays"], result["matched"], result["unequal"]) == (256, 90, 55)
    names = result["names"]
    assert (names["pairs"], names["equal"], names["best"]) == (79092, 6594, 7024)
    assert float(result["probability_upper"]) < 0.01
    # A cyclic tag is perfectly recoverable by a map even with no repeats.
    table = [[0] * 12 for _ in range(12)]
    memory.tally(table, [(i % 12, (i + 5) % 12) for i in range(49)])
    score = memory.summarize(table)
    assert score["equal"] == 0 and score["best"] == 48


def test_return_version_matters():
    board = release.federation(0)
    pages = candidate.settle(board, release.opening(board, False), seed=202612220004)
    _, path = release.path_and_clocks(board, pages, False)
    n = memory.exchange(path)
    assert n == 228
    changed = memory.swapped(pages, path, n)
    _, alt = release.path_and_clocks(board, changed, False)
    assert path[n + 4 :] == alt[n + 4 :]
    # Keep the wrong version on both copies of the first return.
    copy = deepcopy(changed)
    sender = alt[n + 1][0]
    event = [e for e in copy[sender // 12]["sent"] if e[0] == sender and e[3] == 15][
        alt[n + 1][2]
    ]
    event[5] += 1
    with pytest.raises(ValueError):
        readings.visits_from_pages(board, copy)


def test_held_out_first_passage():
    stored = json.loads(forecast.FILE.read_text())
    assert forecast.check() == stored
    assert stored["steps"] == 156165 and stored["residual"] == 5094
    assert stored["stopped"] == {"12": 397, "32": 457, "128": 934}
    assert abs(stored["units"]) < 1


def test_multiple_surpluses():
    stored = json.loads(balances.FILE.read_text())
    assert balances.verify() == stored
    for r in stored.values():
        assert r["cost"] - 6 * r["steps"] == r["uncorrected"] > 1400000
        assert abs(r["residual"]) < 52000
        assert r["residual"] == r["uncorrected"] - 12 * r["excess"]


def test_mask_reader():
    tab = mask_loss.kernel()
    means, var, cov = mask_loss.moments(tab, 210)
    assert np.max(abs(var[:, 0])) < 1e-10 and np.max(abs(cov[:, 0])) < 1e-10
    assert tab[0, 0] == pytest.approx(2 / (1 + sqrt(1 + mask_loss.H)))
    assert means[2, 143] == pytest.approx(sqrt(2))
    # Rotate the receiver assignment when everyone used the opening
    # service only. Both readings must be unchanged.
    out = mask_loss.calculate(
        np.zeros((4, 4), int), np.array([4, 4, 4, 4]), np.zeros(4, int)
    )
    assert out["change"] == dict(rank=0.0, mask=0.0, sd=0.0)
    assert out["measured"]["sd"] == 0.0
    measured = mask_loss.verify()
    saved = json.loads(mask_loss.FILE.read_text())
    for key, case in measured.items():
        for mode in ("measured", "shifted", "change"):
            for field, number in case[mode].items():
                assert number == pytest.approx(saved[key][mode][field], abs=1e-8)
        assert case["change"]["mask"] > 0 and case["change"]["rank"] > 0
