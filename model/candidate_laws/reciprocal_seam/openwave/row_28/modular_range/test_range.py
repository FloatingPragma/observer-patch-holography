import json
import sys
from types import ModuleType
from pathlib import Path

import numpy as np

from model.candidate_laws.reciprocal_seam.openwave.row_28.modular_range import read

DATA = json.loads(Path(__file__).with_name("record.json").read_text())


def test_ideal_control():
    t = np.array([0, 1, -1]) * np.arctanh(0.5)
    d = np.abs(t[:, None] - t)
    for gain in [0.7, 1.0, 1.6]:
        for p in [1.5, 2.0, 5.0]:
            v = np.stack(
                [
                    (2 / (np.cosh(d) + np.cosh(2 * np.pi * gain * s))) ** p
                    for s in read.TIMES
                ]
            )
            r = read.infer(v, p)
            np.testing.assert_allclose(r["held_second"], read.columns(v)[:, 2])
            np.testing.assert_allclose(r["implied_area_fractions"], [0.25, 0.25])
            assert abs(r["nonadditivity"]) < 1e-10
            assert np.all(r["any_range_ceiling"] + 1e-10 >= read.columns(v)[:, 2])
            x, y, z = read.columns(v).T
            assert np.all(z <= read.ceiling(x, y, 1.5) + 1e-10)


def test_registered_excess_and_precision():
    o = DATA["banks"]["registered"][1]
    x, y, z = np.array(o["responses"]).T
    assert o["centre"] == "generic_1"
    # In the positive domain, the ceiling decreases with x and increases with y.
    eps = 1.0e-4
    assert np.min(z - eps - read.ceiling(x - eps, y + eps)) > 0.007
    assert all(
        a["unresolved_bound"] < 4e-7 for bank in DATA["banks"].values() for a in bank
    )


def test_round_and_changed_reference():
    for bank in DATA["banks"].values():
        for row in bank:
            v = np.array(row["responses"])
            np.testing.assert_allclose(
                read.ceiling(v[:, 0], v[:, 1]),
                row["1.5"]["any_range_ceiling"],
                rtol=1e-7,
            )
    offsets = []
    for label in ("conformal", "minimal"):
        speeds = []
        for o in DATA["banks"][label]:
            a, b, c = o["responses"][0]
            speeds.append(abs(c - read.ceiling(a, b)))
        offsets.append(speeds)
    assert max(offsets[0]) < 0.0006 < 0.005 < min(offsets[1])


def test_portable_replay(monkeypatch):
    # Simulate previously collected experiments with the same bare module names.
    others = {name: ModuleType(name) for name in ("caps", "chart", "control", "screen", "vacuum")}
    for name, module in others.items():
        monkeypatch.setitem(sys.modules, name, module)
    path = sys.path.copy()
    read.verify(read.portable(read.measure()), DATA)
    assert sys.path == path
    assert all(sys.modules[name] is module for name, module in others.items())
