"""Finite resolution, passive delivery, independent replay and counterexamples."""

import numpy as np
from ...unison import observer
from ...unison_loom.circuit_work.release import compare
from ..release import trial
from ..material import WIDTH
from .audit import audit_signs, code, closest, radius, local_pair
from .probe import N, Apparatus, model


def test_separated_measurement_band_and_loom_aliases():
    for homes in (80, 320):
        spindle = code("spindle", homes)
        r = radius(homes)
        assert closest(spindle) > 2 * r
        assert closest(code("loom", homes)) < r
    for hand in ("spindle", "loom"):

        def signs(k):
            return 1 + np.rint((1 + model(hand, k)) * N / 2).astype(int)

        candidates = local_pair(signs(4), signs(1), code(hand, 80), radius(80), 240)
        assert (1, 4) in candidates
        if hand == "loom":
            assert (1, 16) in candidates and len(candidates) == 210
        else:
            assert candidates == [(1, 4)]


def test_a_finite_inventory_does_not_force_all_turns():
    def h(k):
        return k - int(k == 127)

    counts = {}
    for i in range(1, 240):
        for j in range(1, 241 - i):
            value = i * h(j) + j * h(i)
            assert counts.setdefault(i * j, value) == value
    assert counts[127] != 2 * 127
    assert 2 * h(127) + 127 * h(2) != h(254) + 254 * h(1)


def test_added_detectors_are_passive_on_the_physical_records():
    main = trial("spindle", 1, 7092, 0, True, instrument=Apparatus("spindle", 7092))
    other = trial(
        "spindle", 1, 7092, 0, True, reverse=True, instrument=Apparatus("spindle", 7092)
    )
    compare(main, other, hands=True)
    no_meter = trial("spindle", 1, 7092, 0, True)
    assert main[0] == no_meter[0]
    for k, data in main[1].items():
        target = no_meter[1][k]
        if k == "lab":
            t, n, w = data.shape
            assert np.array_equal(data[:, :, : 4 + n], target[:, :, : 4 + n])
            samples = data[:, :, 4 + n :].reshape(t, n, -1, Apparatus.width)
            assert np.array_equal(
                samples[:, :, :, :WIDTH], target[:, :, 4 + n :].reshape(t, n, -1, WIDTH)
            )
        else:
            assert np.array_equal(data, target)
    info, table, _, _ = observer.delivered(*main, who=79, corner_bundle=True)
    result = audit_signs("spindle", info, table)
    assert result["counts"]["cycles"] == result["counts"]["single"] > 0
    assert result["counts"]["cross_rest"] > 0
