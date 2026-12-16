"""Check actual five-write schedules and an independent real-frequency reduction."""

import json
from math import sin

import numpy as np

from . import phase_flight as pf


def raw(layers, target, shutter):
    """All mark times in parallel, selected turn applied explicitly in each column."""
    offsets = np.asarray(
        json.loads(pf.echo.OUT.read_text())["with_departures"]["offset_twice"]
    )
    starts = (31 - offsets) // 2
    local = pf.HOME
    change = local + 3
    blank = np.zeros((len(offsets), pf.WINDOW + 2), complex)
    steps = [np.array(a) for a in layers]
    saved = []
    for t in range(1, starts[local] + 5 * pf.WINDOW + 1):
        i = steps[(t - 1) % 5]
        diff = 0.5 * (1 + 1j) * (blank[i] - blank[i + 1])
        blank[i] -= diff
        blank[i + 1] += diff
        if t == starts[local]:
            blank[local] = 1
        age = t - starts[target]
        if age >= 0 and age % 5 == 0 and age // 5 <= pf.WINDOW:
            blank[target, age // 5] *= -1
        if shutter and t > starts[change] and (t - starts[change]) % 5 == 0:
            blank[change] *= -1
        age = t - starts[local]
        if age >= 0 and age % 5 == 0:
            plus = blank[local, -1]
            minus = np.mean(blank[local, : age // 5 + 1])
            saved.append([plus.real, plus.imag, minus.real, minus.imag])
    return 0.5 + np.array(saved) / 2


def test_registered_marks():
    for arm in (False, True):
        rows = pf.records(arm)
        assert rows.min() >= 0 and rows.max() <= 1
        layers = json.loads(
            (pf.OUT.parent.parent / "rest_reference" / "step.json").read_text()
        )["layers"]
        for j, slot in enumerate(pf.STATIONS[1:]):
            np.testing.assert_allclose(
                rows[j], raw(layers, slot, arm), rtol=0, atol=2e-14
            )


def test_held_phase_and_error():
    receipt = json.loads(pf.OUT.read_text())
    direct = pf.report()
    for name in direct.keys() - {"bands"}:
        assert direct[name] == receipt[name]
    assert direct["held"] == {"positive": 4, "lower": 68}
    assert direct["relay"] == [0, 6.5, 10, 16.5]
    for record, old in zip(direct["bands"], receipt["bands"], strict=True):
        for key, item in record.items():
            np.testing.assert_allclose(item, old[key], rtol=1e-9, atol=5e-12)
        k = record["k"]
        z = pf.window(k)
        amp = np.array(record["amplitudes"]) @ np.array([1, 1j])
        ideal = (
            z
            / (2 * (1 + z * z))
            * np.exp(2 * np.arange(1, 4) * (-pf.ATTENUATION + 1j * k))
        )
        assert np.max(abs(amp - ideal)) < record["tail"] + 1e-14
        np.testing.assert_allclose(
            record["speed"], sin(k) / (2 * sin(record["omega"])), rtol=0, atol=1e-12
        )
        assert abs(record["S"] - 2 * record["near_phase"]) < 1e-9
        assert abs(record["S"] - 4 * k) < 1e-9
        assert abs(record["lossless"] - 4 * k) < 1e-9
        assert record["truncation_angle"] < 1.1e-9
        assert record["angle_at_1e10"] < 0.00027
    held = direct["bands"][-1]
    assert held["k"] == 1.8 and 2.12 < held["control"] < 2.13


def test_short_continuation():
    h = pf.taps(pf.records()[:, :8])
    decoder = pf.real_branch()
    np.testing.assert_allclose(
        h[:, 1:8] @ decoder, np.eye(7)[[2, 4, 6]], rtol=0, atol=1e-10
    )
    assert np.sum(abs(decoder) * np.arange(2, 9)[:, None]) == 90400
    # A user-supplied shutter spoils continuation from the short record.
    wrong = pf.taps(pf.records(True)[:, :8])[:, 1:] @ decoder
    assert np.max(abs(wrong - np.eye(7)[[2, 4, 6]])) > 1
