"""Independent checks of the modular calibration and readout at separate taps."""

import json

import numpy as np
from scipy.linalg import expm, logm, toeplitz

from ...openwave.row_28 import guide_current as guide
from . import cut_clock as c

DATA = json.loads(c.INPUT.read_bytes())["probabilities"]
FILE = json.loads((c.HERE / "cut_clock.json").read_bytes())


def test_common_instrument():
    # Independent closed return formula for the pilots actually used by six_cuts.
    w = c.read(DATA, "AA")[0]
    assert np.max(abs(w - guide.theory(770))) < 1e-12
    remote = c.read(DATA, "AB")[0]
    assert np.max(abs(remote - c.read(DATA, "BA")[0])) < 1e-12
    assert abs(w[1].imag + 0.5) < 1e-12
    assert abs(remote[:2]).max() < 1e-12
    assert abs(remote[2].imag + 0.0625) < 1e-12


def test_tomita():
    w = c.read(DATA, "AA")[0]
    n = 17
    g = toeplitz(w[:n])
    delta = np.linalg.solve(g, g.conjugate())
    z = c.Clock(w, n)
    t = 0.1
    m = z.move(np.eye(n), np.full(n, t))
    assert abs(m - expm(1j * t * logm(delta))).max() < 1e-10
    assert abs(m.T @ g @ m - g).max() < 1e-11
    assert abs(z.move(m, np.full(n, -t)) - np.eye(n)).max() < 1e-11


def test_timing():
    # Directly sum all the real tap lags of a single displaced reading.
    first, _ = c.cross(DATA)
    j = 89
    response = {}
    for k in range(-c.PAD, c.END + c.PAD):
        order = "AB" if k >= j else "BA"
        x, y = np.moveaxis(2 * np.array(DATA[abs(k - j)][order]) - 1, -1, 0)
        a, b = np.sum((x + 1j * y) * guide.PILOTS, axis=0)
        response[k] = (a * b).imag * (1 if k >= j else -1)
    for degree in (1, 2):
        val = sum((k + 0.5) ** degree * v / degree for k, v in response.items())
        assert abs(val - first[degree - 1, j]) < 1e-8


def test_remote_timing_and_controls():
    assert max(np.diff(FILE["grid_ratios"])) < -2 * FILE["grid_error"]
    assert FILE["grid_error"] < 4e-7
    for row in FILE["rows"]:
        ratio = row["expected"]
        measured = row["remote"]["age_ratio"]
        assert row["word_ratio_error"] < 6e-6
        if tuple(row["cuts"]) in [(4, 0), (7, 0)]:
            assert abs(measured - ratio) > 0.075
            assert row["grid_bracket"] is None
            continue
        lower, upper = row["grid_bracket"]
        assert lower < row["modular_interval"] < upper
        assert abs(upper - lower - FILE["grid_step"]) < 1e-10
        assert abs(measured - ratio) < 0.0018
        assert abs(row["opposite"]["age_ratio"] - ratio) > 0.23
        assert abs(row["one_window"]["age_ratio"] - ratio) > 0.038
    for start in range(0, 40, 10):
        vals = FILE["rows"][start : start + 10]
        reset = np.prod([r["remote"]["age_ratio"] for r in vals[:7]])
        assert abs(reset - vals[-1]["expected"]) < 0.00026
        assert abs(reset - vals[-1]["remote"]["age_ratio"]) > 0.11


def test_record_replay_and_separate_clock_grid():
    rerun = c.clean(c.make())

    def compare(a, b):
        if isinstance(a, dict):
            assert a.keys() == b.keys()
            for k in a:
                compare(a[k], b[k])
        elif isinstance(a, list):
            for x, y in zip(a, b, strict=True):
                compare(x, y)
        elif isinstance(a, float):
            assert abs(a - b) < 1e-8
        else:
            assert a == b

    compare(FILE, rerun)
    # No geometric target is available in this replay of the full scan.
    w = c.read(DATA, "AA")[0]
    fs, _ = c.windows(w, np.exp(-2 * np.pi * c.TICKS))
    mat, err = c.cross(DATA)
    _, x, _ = c.measures(mat, err, fs["both"])
    assert abs(x / x[0] - FILE["grid_ratios"]).max() < 1e-9


def test_home_calibration_resolution():
    # Perturb each terminal probability at A by 1e-15, all cross
    # probabilities by 1e-12. Bound both modular powers on the entire grid.
    home, delta = c.read(DATA, "AA")
    transfer = 1.0
    for n, gap in zip([c.L, c.END], FILE["window_gaps"], strict=True):
        s = toeplitz(home[:n]).real
        least = np.linalg.eigvalsh(s)[0]
        rho = 2 * delta[:n].sum() / 1000 / least
        z = 2 * rho / (1 - rho)
        assert z < gap - 1e-11
        # Both signed parameters have magnitude below .2.
        transfer *= 1 + z + 0.4 * z / (gap - 1e-11 - z)
    samples = np.exp(-2 * np.pi * c.TICKS)
    assert max(abs(np.log(samples / (2 - samples)) / (2 * np.pi))) < 0.2
    f, _ = c.windows(home, samples)
    h = f["start"][:, 0]
    change = (transfer - 1) * np.sqrt(h @ s @ h / least)
    mat, err = c.cross(DATA)
    shifted = change * np.linalg.norm(abs(mat) + err, axis=1)
    grid = f["both"]
    a, b = mat @ grid
    da, db = err @ abs(grid) + shifted[:, None]
    t = b / a
    dt = (db + abs(t) * da) / (abs(a) - da)
    _, idle, idle_error = c.measures(mat, err, f["start"])
    budget = (dt + abs(t / idle) * idle_error) / (abs(idle) - idle_error)
    assert budget.max() < 0.00009
    for row in FILE["rows"]:
        if row["grid_bracket"]:
            i, j = np.rint(np.array(row["grid_bracket"]) * 1024).astype(int)
            assert (
                t[i] / idle[0] - budget[i] > row["word_ratio"] + row["word_ratio_error"]
            )
            assert (
                t[j] / idle[0] + budget[j] < row["word_ratio"] - row["word_ratio_error"]
            )
