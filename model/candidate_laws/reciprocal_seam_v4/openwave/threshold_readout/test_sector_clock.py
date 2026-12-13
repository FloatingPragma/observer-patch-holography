"""Change the charge-transfer clock while preserving all eight internal responses."""

import json
from pathlib import Path

import numpy as np

from . import sector_clock as c

D = json.loads(Path(c.__file__).with_suffix(".json").read_bytes())
U = D["unit"]


def test_native_replay():
    c.verify(c.read(), D)
    assert D["holders"][8:] == [1557806850, 1557806862]


def test_selection_and_charge_mark():
    g = c.s.Guide()
    fields = g.data[-1]
    assert np.array_equal(fields[:, 8], -np.asarray(c.s.p.e.m.Q)[g.data[0][:, 9]])
    assert set(fields[:, 8].tolist()) == {-1, 0, 3}
    for k, (_, perm) in enumerate(g.gates):
        # Statements on every label and colour, independent of phase sizes.
        assert np.array_equal(fields[:, 8], fields[perm, 8]) == (k != 8)
    pair = np.isin(g.data[0][:, 8:], [4, 5]).all(1)
    unlike = g.data[0][:, 8] != g.data[0][:, 9]
    at = pair & unlike
    end = g.gates[8][1]
    assert np.array_equal(end[end], np.arange(len(end)))
    assert np.all(abs(fields[at, 8] - fields[end[at], 8]) == 3)
    # An unread charge copy intervening between signs removes every
    # measured off-diagonal. End swap alone can make such coherences.
    assert np.all(fields[at, 8] != fields[end[at], 8])
    assert np.all(fields[~at, 8] - fields[end[~at], 8] != 3)


def clocks(item):
    first = np.array(item["initial_signs"]) / U
    result = []
    for trial in item["trials"]:
        raw = np.array(trial["reports"]) / U
        assert min(raw.ravel()) >= 0
        assert np.all(raw.sum(-1) <= np.r_[first, 1] + 2e-9)
        s = raw[..., 0] - raw[..., 1]
        z = s[:, 0] + 1j * s[:, 1]
        measured = z[:, 0] - z[:, 1]
        pred = np.array(trial["predicted"]) / U
        assert max(abs(measured - (pred[:, 0] + 1j * pred[:, 1]))) < 5e-9
        line = z[:, 2]
        assert abs(measured[0]) > 0.06
        assert abs(line[0]) > 0.0026
        assert abs(abs(line[0]) ** 2 - item["lowest_weight"] / U) < 1e-9
        angle = -np.angle(line / line[0])
        assert abs(angle[1] - angle[-1] / 32) < 1e-6
        assert abs(angle[-1] / 32 - trial["first"] / U) < 2e-8
        assert trial["next_folded"] > abs(trial["first"]) + 700000
        result.append((angle[-1] / 32, measured[2]))
    return np.array(result).T


def test_charge_clocks_and_held_sharp_prediction():
    assert D["stops"] == [0, 1, 12, 32] and D["biases"] == [0, 1000000]
    n, p = D["N"], D["P"]
    assert n["least_duration_rank"] == 7 and p["least_duration_rank"] == 6
    assert n["least_duration_weight"] == p["least_duration_weight"] == 212585
    assert n["least_duration_angle"] == -p["least_duration_angle"] == 12760746
    assert n["internal"]["gap"] == -7262915 and p["internal"]["gap"] == -2094689
    an, cn = clocks(n)
    ap, cp = clocks(p)
    assert an[1].real < an[0].real < 0 < ap[1].real < -ap[0].real / 3
    angle_error = 2 * np.arcsin(np.sqrt(2) * 1e-6 / 0.0026)
    assert angle_error * 33 < np.pi and angle_error / 32 < 0.000034
    for a, other in ((an, cp), (ap, cn)):
        # The opposite response rotates with the opposite bias charge.
        delta = (a[1] - a[0]).real
        assert abs(other[0] * np.exp(12j * delta) - other[1]) < 1e-8
        err = 2 * np.sqrt(2) * 1e-6 + 12 * 0.000068 * (abs(other[0]) + 2e-6)
        assert err < 0.000025
        assert abs(other[0] - other[1]) > 0.000042
