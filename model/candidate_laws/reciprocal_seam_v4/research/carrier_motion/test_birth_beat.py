"""Independent v4 evolution, endpoint clocks and phase controls."""

from copy import deepcopy
from functools import cache
from math import log

import numpy as np
import pytest
from scipy.linalg import expm, schur
from scipy.signal.windows import chebwin

from . import birth_beat as beat
from . import born
from .test_motion import saved

MARKS = {74: 0, 25: 1, 98: 2, 31: 4, 17: 5, 59: 7, 66: 9, 12: 10}


@cache
def gates():
    source, trials = born.archive()
    s, w, _el, b, _ = born.release(source)
    by = np.array([[np.where(row == 4)[0][0], np.where(row == 5)[0][0]] for row in w])
    back = [by.tolist().index(q) for q in trials["upper_lower"]]
    M = np.eye(20)
    for layer in s.layers:
        M = expm(-1j * s._generator(layer)) @ M
    M = M[np.ix_(back, back)]
    b = b[back]
    assert np.max(abs(M.conj().T @ M - np.eye(20))) < 1e-13
    return M, b


def match(a, b):
    if isinstance(a, dict):
        assert a.keys() == b.keys()
        for k in a:
            match(a[k], b[k])
    elif isinstance(a, (tuple, list)):
        for x, y in zip(a, b, strict=True):
            match(x, y)
    elif isinstance(a, float):
        np.testing.assert_allclose(a, b, atol=1e-8, rtol=1e-6)
    else:
        assert a == b


def test_calibration_against_independent_hamiltonian():
    raw = saved("birth_beat_signs")
    M, b = gates()
    T, V = schur(M, output="complex")
    z = np.diag(T)
    w = abs(V.conj().T @ b) ** 2
    order = np.argsort(-w)
    w = w[order]
    z = z[order]
    phase = np.angle(z[1] / z[0])
    dt = phase / log(w[0] / w[1])
    seq = [b]
    for _ in range(64):
        seq.append(M @ seq[-1])
    amp = np.array(seq) @ b.conj()
    reference = amp * (amp[1].conj() / abs(amp[1])) ** np.arange(65)
    q = beat.make()
    match(q, saved("birth_beat"))
    assert q["increments"] == [1, 1, 2, 1, 2, 2, 1]
    assert q["delayed_separation"] > 2.5
    for record, branch in zip(raw["panels"], q["panels"], strict=True):
        m, e = beat.moments(record["calibration"], raw["digits"])
        assert np.all(abs(reference - m) < e + 1e-13)
        fit = branch["calibration"]
        assert np.all(abs(np.array(fit["weights"]) - w) < fit["weight_radii"])
        angles = np.array(fit["lines"])
        assert max(abs(z / z[0] - np.exp(1j * (angles - angles[0])))) < 1e-9
        assert fit["beat"] == pytest.approx(phase, abs=2e-10)
        assert fit["third_angle"][1] < -1.62 and fit["third_prediction"][0] > 0.52
        assert fit["third_prediction"][1] < 0.54
        assert branch["order"] == list(MARKS)
        for tag, elapsed in MARKS.items():
            lo, hi = branch["stamps"][str(tag)]["time"]
            assert lo <= elapsed * dt <= hi
    # Removing access to the phase comparison must prevent inference.
    bad = deepcopy(raw["panels"][0]["calibration"])
    bad["turns"][8] = [0] * 4
    with pytest.raises(ValueError):
        beat.weighted_spectrum(bad, raw["digits"])


def test_every_delayed_colour_and_window():
    raw = saved("birth_beat_signs")
    M, b = gates()
    n = len(raw["panels"][0]["records"][0]["colour"])
    mask = chebwin(n, beat.DB)
    mask /= mask.sum()
    t = np.arange(n)
    data = saved("free_pair")["upper_lower"]
    runs = []
    for _ in range(n + max(MARKS.values())):
        runs.append(abs(b) ** 2)
        b = M @ b
    for panel, h in zip(raw["panels"], (0, 4), strict=True):
        values = np.array(runs) @ np.array([h not in a for a in data])
        for r in panel["records"]:
            start = MARKS[r["tag"]]
            assert (
                abs(
                    np.array(r["colour"]) / raw["shots"] - values[start : start + n]
                ).max()
                < beat.TOL
            )
        # Inner and outer bands checked against exact beat spacings.
        clk = beat.read(panel, raw)
        z = np.array(clk["calibration"]["lines"])
        freqs = z[:, None] - z - clk["calibration"]["beat"]
        w = np.exp(1j * freqs[:, :, None] * t) @ mask
        assert abs(w[1, 0] - 1) < 1e-11
        w[1, 0] = 0
        assert abs(w).max() < 1.01e-8
        short = deepcopy(panel)
        for row in short["records"]:
            row["colour"] = row["colour"][:256]
        with pytest.raises(ValueError, match="band"):
            beat.read(short, raw)
        dead = deepcopy(panel)
        for row in dead["records"]:
            row["colour"] = [raw["shots"] // 2] * n
        with pytest.raises(ValueError, match="No clock"):
            beat.read(dead, raw)
