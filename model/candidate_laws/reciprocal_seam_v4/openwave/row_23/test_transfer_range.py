"""Check phase predictions, activation chronology, prices and source preservation."""

import json

import numpy as np

from . import transfer_range as t

DATA = json.loads(t.OUT.read_bytes())


def test_replay():
    calc = t.read()
    for k, v in calc.items():
        if k in ("lower", "colour"):
            for label, a in v.items():
                assert abs(np.array(DATA[k][label]) - a).max() < 100
        else:
            assert DATA[k] == v


def test_matched_frequencies_and_held_signal():
    source = json.loads(t.s.OUT.read_bytes())
    raw = (
        np.array(source["trials"]["base"]["live"]).reshape(-1, 2, 2, 2, 2)
        / source["unit"]
    )
    z = t.s.phasors(raw)
    for i, key in enumerate(("lower", "colour")):
        row = {k: np.array(v) / DATA["unit"] for k, v in DATA[key].items()}
        assert max(abs(row["launch"] - z[0, i])) < 1e-10
        for metric in (
            "upper",
            "lower",
            "square_over_36",
            "odd",
            "electric_B",
            "odd_B",
            "near",
        ):
            assert np.max(abs(row[metric][:, 0] - row[metric][:, 1])) < 1e-9
        for name in ("near", "odd_B", "far_11"):
            a, b, c, d, e = row[name]
            np.testing.assert_allclose(
                e, (c + d) / 2 + (c - d + a - b) / (2 * np.sqrt(2)), atol=4e-11, rtol=0
            )
        for control in ("far_10", "blocked"):
            assert abs(row[control] - row[control][0]).max() < 1e-9
        a, b, c, d, e = row["far_11"]
        assert abs(c[0] - c[1]) + abs(d[0] - d[1]) < 1e-9
        assert min(a[0] - b[0], b[1] - a[1]) > (0.000264, 0.00151)[i]
        assert e[0] - e[1] > (0.000187, 0.00106)[i]
        assert max(abs(row["near"][0] - row["near"][1])) > 0.01
        assert abs(row["odd_B"][0, 0] - row["odd_B"][2, 0]) > 0.001


def test_direct_count_evolution():
    # Same calibrated initial line, separate matrix-free application, pulse after A.
    g = t.s.c.h.s.Guide()
    _, start = t.launches(g)
    local = [(np.eye(5) + a - 1j * (np.eye(5) - a)) / 2 for a in g.signs]
    gates = [t.s.c.h.s.p.e.m.gate(j, g.data, local) for j in range(8)]
    drift = np.exp(-1j * g.d.sum(1))[:, None, None]
    w = g.data[0]

    def advance(y, layer):
        y *= drift
        for j in layer:
            gates[j](y)

    ix = g.gates[8][1]
    bank = []
    for k in (5, 1):
        y = start.reshape(-1, 5)[ix].copy()
        y[w[:, 9] != k] = 0
        for _ in range(48):
            bank.append(y.copy())
            for row in t.s.LAYER:
                advance(y[:, :, None], row)
    y = np.stack(bank, axis=2)
    for n in range(1, 12):
        advance(y, t.s.LAYER[(n - 1) % 4])
        if n == 1:
            y = np.concatenate([y, y], axis=2)
            y[w[:, 8] == 4, :, :96] *= 1j
            y[w[:, 8] == 4, :, 96:] *= -1j
        probs = np.sum(abs(y[w[:, 0] == 4]) ** 2, axis=(0, 1)).reshape(2, 2, 48)
        if n < 11:
            assert abs(probs[0] - probs[1]).max() < 1e-11
    for j, k in enumerate(("lower", "colour")):
        mix = np.array(t.WEIGHTS[j], float)
        mix /= mix.sum(1)[:, None]
        expected = np.array(DATA[k]["far_11"][:2]) / DATA["unit"]
        assert abs(probs[:, j, :] @ mix.T - expected).max() < 1e-9


def test_early_blank_calibrates_the_lottery():
    error = 1e-5
    for i, name in enumerate(("lower", "colour")):
        row = DATA[name]
        blank = np.array(row["far_10"][2]) / DATA["unit"]
        phase = np.array(row["far_11"]) / DATA["unit"]
        diff = phase[0] - phase[1]
        weight_error = 2 * error / (abs(blank[0] - blank[1]) - 2 * error)
        assert 0 < weight_error < (0.052, 0.0024)[i]
        assert (
            2 * error + weight_error * abs(diff[0] - diff[1]) < (0.000048, 0.000028)[i]
        )
        assert abs(phase[2, 0] - phase[2, 1]) < 1e-9
