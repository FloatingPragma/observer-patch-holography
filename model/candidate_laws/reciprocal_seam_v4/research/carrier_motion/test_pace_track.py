"""Checks independent of the position, clock and three-bit decoders."""

from copy import deepcopy

import numpy as np
import pytest

from . import axis_words as w
from . import pace_track as t


def test_sharp_location_kernel_on_every_neutral_fibre():
    _, sec, _, seats = w.apparatus()
    U = w.calibrated_period()
    mask = seats == 1
    P = mask / np.sqrt(20)
    T = abs(P.T @ U @ P) ** 2
    reachable = t.reachability(t.load("pace_logs")["source"])
    for i in range(7):
        assert {int(j) for j in np.flatnonzero(T[:, i] > 1e-10)} == reachable[i]
        for j in range(7):
            block = U[np.ix_(mask[:, j], mask[:, i])]
            np.testing.assert_allclose(
                block.conj().T @ block, T[j, i] * np.eye(20), atol=1e-13, rtol=0
            )
    # Reading a link once at its service commutes through all later
    # services before the return. It need not commute through the next.
    flux = np.array(sec.fluxes)
    checked = 0
    layers = [sec._generator(active) for active in sec.layers]
    for n, active in enumerate(sec.layers):
        for e in active:
            x = flux[:, e] != 0
            for h in layers[n + 1 :]:
                assert not np.any(h[np.ix_(x, ~x)])
            assert np.any(layers[n][np.ix_(x, ~x)])
            checked += 1
    assert checked == 6


def test_all_visits_and_forecast_from_first_pair():
    report = t.run()
    saved = t.load("pace_track")
    assert report["dimension_checks"] == saved["dimension_checks"]
    assert report["paths"] == 1351
    for team in report["receivers"]:
        assert team["observed_visits"] == 20480
        assert team["equal_count"] == 792 and team["arbitrary_count"] == 676
        assert team["first_arbitrary_example"]["sites_one_based"] == [7, 1, 2, 2, 3]
    assert report["max_transformed_step_difference"] < 3.1e-5
    _, _, _, seats = w.apparatus()
    P = (seats == 1) / np.sqrt(20)
    U = P.T @ w.calibrated_period() @ P
    v = np.linalg.matrix_power(U, 19)[:, 6]
    words = t.domain(report["source"])
    # An independent Born sum, one projection per mark.
    amplitudes = v[words[:, 0]] * U[words[:, 1:], words[:, :-1]].prod(axis=1)
    rates = abs(amplitudes) ** 2
    assert abs(rates.sum() - 1) < 1e-12 and min(rates) > 1e-6
    loc = np.asarray(t.load("pace_frame")["panels"][1]["positions"])
    positions = loc[words]
    g = np.diff(positions, n=2, axis=1)
    good = abs(np.linalg.det(g)) > 0.1
    repeated = np.array([len(set(row)) == 4 for row in words])
    assert good.sum() == 321 and (good & repeated).sum() == 274
    for key, mask in [("equal", good), ("any_positive_durations", good & repeated)]:
        lo, hi = report["forecast"][key]
        assert lo < rates[mask].sum() < hi
    assert np.linalg.svd(g[good], compute_uv=False).min() > 0.03
    # The time/space volume is invariant under adding a constant speed.
    speed = np.array([0.12, 0.35, -0.18])
    np.testing.assert_allclose(
        np.diff(positions + np.arange(5)[:, None] * speed, 2, axis=1), g, atol=1e-13
    )
    # Forgetting an intervention differs from skipping it.
    assert max(abs(abs(U @ v) ** 2 - abs(U) ** 2 @ abs(v) ** 2)) > 0.01


def test_private_clocks_and_same_copy_overlap():
    archived = t.load("pace_logs")
    computed = t.generate()
    assert archived["teams"] == computed["teams"]
    clock = t.load("dial_clock")["reports"]
    src = archived["source"]
    panels = []
    for bank in archived["teams"]:
        private = [p for p in clock if p["receiver"] in {q["home"] for q in bank}]
        args = (private, src["holders"], archived["launch"])
        visits, meta = t.decode(bank, *args)
        v2, _ = t.decode(bank[::-1], *args)
        np.testing.assert_equal(v2, visits)
        assert max(meta["query_lengths"]) == 3
        panels.append(visits)
        with pytest.raises(ValueError, match="cuts"):
            t.decode(bank[:-1], *args)
        damaged = deepcopy(bank)
        damaged[0]["local"].popitem()
        with pytest.raises(ValueError, match="appointments"):
            t.decode(damaged, *args)
        # Flipping all bits on one contact should fail on at least
        # one trial even when the spare questions are used only at the end.
        damaged = deepcopy(bank)
        for tape in damaged[0]["local"].values():
            tape[0] = bytes(255 - x for x in bytes.fromhex(tape[0])).hex()
        with pytest.raises(ValueError, match="electric"):
            t.decode(damaged, *args)
    assert np.array_equal(*panels)
