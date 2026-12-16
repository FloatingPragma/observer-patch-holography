"""Recheck extrema from separate tail sums and elementary link bounds."""

import json

import numpy as np

from . import moving_ruler as m


def test_receipt_and_controls():
    data = json.loads(m.OUT.read_text())
    assert m.report() == data
    assert data["holders"] == [4174, 2646, 4908, 175]
    db = json.loads(m.WIDE.read_text())
    assert len(db["trials"]) == 6
    blank = np.arange(200) / 199
    step = blank.copy()
    step[1:105] -= 0.0003

    def lowest(link, held=False):
        # Relax each link limit in both directions from the known positions.
        dr = np.zeros(200)
        dr[1:105] = -1
        if held:
            dr[64] = -5e-6
        for i in range(1, 105):
            dr[i] = max(dr[i], dr[i - 1] - link)
        for i in reversed(range(1, 105)):
            dr[i] = max(dr[i], dr[i + 1] - link)
        return blank + dr

    controls = {
        "step_shift": step,
        "tent_shift": lowest(9e-6),
        "held_floor": lowest(9e-6, True),
    }
    for law in controls.values():
        assert law[0] == 0 and np.array_equal(law[105:], blank[105:])
        assert min(np.diff(law)) > 0 and law[81] - law[64] > 0.01
    answers = []
    for t, row in zip(db["trials"], data["trials"], strict=True):

        def tail(key):
            return np.cumsum(t["end"][key][::-1])[-2::-1]

        def response(live):
            return np.diff(live) @ tail("live") - np.diff(blank) @ tail("blank")

        for key, ruler in controls.items():
            got = response(ruler)
            assert abs(got - row[key] / m.UNIT) < 2e-15
            assert got > 2.8e-6 if key == "held_floor" else got < -3e-6
        limits = data["infima"]
        edge = limits["link"] / m.UNIT
        station = blank.copy()
        station[1:105] -= limits["station"] / m.UNIT
        answers.append([response(station), response(lowest(edge))])
    values = np.array(answers)
    assert np.max(abs(values.max(axis=0))) < 1e-14
    assert np.all(values.argmax(axis=0) == 3)
    assert data["trials"][3]["phase"] == -1 and data["trials"][3]["cells"] == 22


def test_every_positive_return_bin():
    slots = np.arange(200, dtype=np.int64)
    i, j = np.triu_indices(200, 1)
    nominal = 5 * (j - i)
    assert len(nominal) == 19900 and min(nominal) > 0
    shape = np.maximum(0, np.minimum(slots, 105 - slots))
    # Centred clock. Elapsed times relative to the first write in millionths.
    for scale in (0, 9):
        ticks = 5 * 10**6 * slots - 995 * scale * shape
        np.testing.assert_array_equal((ticks[j] - ticks[i] + 500000) // 10**6, nominal)
        assert ticks[-1] == 995 * 10**6
    assert ticks[64] == 319632845

    # Round up from an exact launch edge. Include the common uniform baseline
    # with the same end-to-end elapsed time as both nonuniform alternatives.
    live, blank = map(np.array, m.ceiling_times())
    np.testing.assert_array_equal(live[105:], blank[105:])
    assert (blank[64] - live[64]) / live[-1] > 0.00036
    assert max(abs(np.diff(live - blank))) / live[-1] < 0.000009
    for ticks in (live * 199, blank * 199, slots * live[-1]):
        scale = 10000 * 199
        np.testing.assert_array_equal(
            (ticks[j] - ticks[i] + scale - 1) // scale, nominal
        )
        assert ticks[81] - ticks[64] > 0.01 * ticks[-1]
    data = json.loads(m.OUT.read_text())
    for row, t in zip(
        data["trials"], json.loads(m.WIDE.read_text())["trials"], strict=True
    ):

        def integral(time, key):
            mass = np.array(t["end"][key])
            return np.cumsum(mass[::-1])[-2::-1] @ np.diff(time) / time[-1]

        effect = integral(live, "live") - integral(blank, "blank")
        assert effect < -5.9e-6 and abs(effect - row["ceiling_shift"] / m.UNIT) < 2e-15
