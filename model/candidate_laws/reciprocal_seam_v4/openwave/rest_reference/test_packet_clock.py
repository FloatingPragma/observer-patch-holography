"""Independent two-holder updates, fringe controls and packet bandwidth."""

import json
from pathlib import Path

import numpy as np

from ...runner import check
from . import bandwidth, packet_clock as c, passage as p


def stored(module):
    return json.loads(Path(module.__file__).with_suffix(".json").read_text())


def layers():
    # For each matching collect the two ordered words coupled by each gate.
    for parity in (0, 1):
        for j in range(parity, p.N - 1, 2):
            k = np.arange(p.N)
            k = k[(k != j) & (k != j + 1)]

            def address(x):
                y = np.maximum(k, x)
                return y * (y - 1) // 2 + np.minimum(k, x)

            yield address(j), address(j + 1)


def test_packet():
    data = stored(c)
    check(c.read(), data)
    a, b = p.coordinates(2)
    swaps = list(layers())
    for name, v in (
        ("compact", p.spin(2, 0.5, 100)[1].sum(1)),
        ("split", p.separated()),
    ):
        result = data[name]
        loc = v.copy()
        for t in range(1, 79):
            for x, y in swaps:
                centre, skew = (loc[x] + loc[y]) / 2, (loc[x] - loc[y]) / (2j)
                loc[x], loc[y] = centre + skew, centre - skew
            if t == 1:
                assert (
                    abs(np.vdot(v, loc) - complex(*result["return_amplitude"])) < 1e-13
                )
                phase = np.exp(1j * result["phase"])
                assert (
                    abs(np.linalg.norm(loc - phase * v) - result["chord_rms"]) < 1e-10
                )
            if name == "compact":
                close = float((abs(loc[b - a <= 4]) ** 2).sum())
                assert close >= c.floor(
                    result["initial_close"], result["visibility"], t
                )
    assert data["compact"]["close_floor_78"] > 0.959
    assert data["compact"]["close_floor_20_with_error"] > 0.915
    assert data["split"]["initial_close"] < 0.003
    assert abs(data["split"]["phase"] - data["compact"]["phase"]) > 1.86


def test_close_floors_round_down():
    data = stored(c)
    for label in ("compact", "split"):
        row = data[label]
        close, visibility = row["initial_close"], row["visibility"]
        error = 2 * np.sqrt(2) * c.SCALE * c.EPS
        raw = c.floor(close, visibility, 78)
        reduced = c.floor(close - c.EPS, visibility - error, 20)
        assert 0 <= raw - row["close_floor_78"] < 1e-8
        assert 0 <= reduced - row["close_floor_20_with_error"] < 1e-8
    assert p.reported_lower(0.9590608048908892) == data["compact"]["close_floor_78"]


def test_eraser():
    for name in ("compact", "split"):
        trial = stored(c)[name]
        row = np.array(trial["scores"][1])
        sizes = trial["sizes"]
        a = c.decode(sizes, row)
        # Any common address distribution with the marked preparation's own norms.
        marked = np.average(row, axis=0, weights=sizes)
        assert abs(c.decode([2] * 4, [marked] * 4)) < 1e-13
        # Saturate both real and imaginary component error bounds together.
        delta = p.PHASES * (1 + 1j) * c.EPS
        perturbed = c.decode(sizes, row + np.column_stack((delta.real, delta.imag)))
        assert abs(abs(perturbed - a) - 2 * np.sqrt(2) * c.SCALE * c.EPS) < 1e-13
        assert abs(np.angle(perturbed / a)) <= trial["phase_error"]
        if name == "split":
            assert abs(c.decode(sizes, row) - c.decode([2] * 4, row)) > 1e-10


def test_bandwidth():
    data = stored(c)
    measured = complex(*data["compact"]["return_amplitude"])
    assert abs(measured - p.study.phases(2, 0.5)[2]) > 0.0014
    assert abs(measured - complex(*data["compact_grid"])) < 1e-12
    transferred = c.packet_prediction(stored(bandwidth)["fit"]["order"])
    assert 0.00030 < abs(np.angle(transferred / measured)) < 0.00031
    split = complex(*data["split"]["return_amplitude"])
    assert 0.0009 < abs(split - complex(*data["independent_singles_grid"])) < 0.001
