"""Independent end-block test and predictions from one calibrated opening."""

from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from . import first_open as f


def test_delays():
    data = json.loads(f.OUT.read_bytes())
    assert data == f.read()
    raw = Path(f.m.__file__).with_suffix(".json").read_bytes()
    assert sha256(raw).hexdigest() == data["matched_return_sha256"]
    source = json.loads(raw)
    p = source["reports"]["first"][1] / source["reports"]["first"][0]
    g = np.pi / 4
    t = expm(-1j * np.array([[g, -g], [-g, g + 1 / 12]]))
    assert abs(abs(t[1, 0]) ** 2 - p) < 2e-11
    held, active, changed = np.array(data["full"]) / data["unit"]
    assert np.min(held[:, 0]) > 6.6e-5
    assert np.max(abs(held[:, 0] - active[:, 0])) < 1e-9
    assert np.max(abs(p * held[:, 0] - active[:, 1])) < 1e-10
    assert np.max(abs(active[1:] - changed[1:])) < 1e-10
    assert np.max(changed[0, 1] / held[0, 0]) < 0.216
    passive, working = np.array(data["reduced"]) / data["unit"]
    assert np.max(working[1:, 1] / passive[1:, 0]) < 0.373
    assert np.max(abs(working[1, 1] / working[1, 0] - p)) < 1e-8
    assert np.max(abs(working[2, 1] / working[2, 0] - p)) > 0.34
    assert 1.5e-8 / (6.6e-5 - 1e-8) < 0.00023


def test_action():
    g = f.m.s.Guide()
    apply, (_, native, _) = f.m.visits(g)
    # Three sparse factors in R, including the last idle price.
    electric = np.repeat(g.d[:, 8], 5)
    phase = f.m.s.drift(electric)
    correction = phase @ g.gate(8) @ f.m.s.drift(-2 * electric)
    w = g.data[0]
    quiet = np.repeat((w[:, 8] == w[:, 9]) & (w[:, 8] != 1), 5)
    rng = np.random.default_rng(777)
    x = rng.normal(size=len(quiet)) + 1j * rng.normal(size=len(quiet))
    x[quiet] = 0
    x /= np.linalg.norm(x)
    for _ in range(5):
        h = apply(x)
        y = apply(x, native)
        assert np.linalg.norm(y - correction @ h) < 1e-13
        assert np.linalg.norm((y - h)[quiet]) < 1e-13
        x = h * quiet
