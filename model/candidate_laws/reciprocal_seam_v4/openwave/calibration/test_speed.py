"""Independent template calibration and fibre projection checks."""

from math import pi, sqrt
from pathlib import Path
import json

import numpy as np

from ...runner import check
from ...research.strings.study import amplitude, phases
from . import speed, trio


SAVED = json.loads(Path(speed.__file__).with_suffix(".json").read_bytes())


def test_speed():
    check(speed.read(), SAVED)
    assert SAVED["free_center"] < SAVED["predicted_center"] - SAVED["radius"]
    assert abs(SAVED["whole_center"] - SAVED["predicted_center"]) < SAVED["radius"]
    assert SAVED["observed_close"] > SAVED["close_floor"] > 0.98


def test_template():
    chart = speed.apparatus(False)
    observed = json.loads(Path(speed.__file__).with_name("release.json").read_bytes())
    c, _, p = speed.translated(chart["priority"], *trio.prepare(), shift=0)
    ref = observed["registered"][0]
    assert abs(c - ref["center"]) < 1e-9
    assert abs(p - ref["gaps_below"]["10"]) < 1e-11


def test_projections():
    taper, modes = trio.prepare()
    relative = np.array([complex(*x) for x in modes.values()])
    relative /= np.linalg.norm(relative)
    cells = abs(np.fft.fft(taper, 256)) ** 2
    cells /= cells.sum()
    base = phases(3, (1 + sqrt(10)) / 2)[2]
    w, d = 0, 0
    for j in range(-16, 17):
        delta = 2 * pi * j / 256
        c = 3 * np.tan(delta / 2)
        t = (1 + sqrt(10 + c * c) - c) / 2
        z, _, lam = phases(3, t)
        assert abs(z + np.exp(1j * delta)) < 1e-13
        f = [amplitude(x, t) for x in modes]
        p = cells[j] * abs(np.vdot(relative, f)) ** 2
        w += p
        d += p * abs(lam**50 - base**50 * z**-16) ** 2
    assert abs(SAVED["projection"] - w) < 1e-11
    assert abs(SAVED["dispersion_squared"] - d) < 1e-11
