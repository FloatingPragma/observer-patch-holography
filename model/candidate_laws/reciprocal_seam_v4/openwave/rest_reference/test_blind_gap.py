"""Decode only frequencies. Check launches by direct native replay."""

import json
import numpy as np
import pytest

from . import blind_gap as b


def test_hidden_labels():
    src = json.loads(b.sg.INPUT.read_text())
    saved = json.loads(b.OUT.read_text())
    data = b.report()
    assert data["manifest"] == saved["manifest"] == b.sg.PIN
    assert len(data["tests"]) == 108 and all(t["match"] for t in data["tests"])
    for group, obs in zip(
        src["sources"], np.reshape(data["tests"], (9, 12)), strict=True
    ):
        for row, test in zip(group["settings"], obs, strict=True):
            assert test["error"] < 1e-12
            assert (
                test["n"] == {"uniform": 2, "balanced": 4, "insert": 6}[row["pattern"]]
            )
    for key, rec in data["panels"].items():
        for name, y in rec["raw"].items():
            np.testing.assert_allclose(
                y, saved["panels"][key]["raw"][name], rtol=0, atol=1e-13
            )
        for attempt in rec["choices"][:-1]:
            assert attempt["repeat_error"] > 0.02 and attempt["limit"] < 0.00016
        assert rec["angle_tolerance"] < 0.00022
        assert abs(saved["panels"][key]["forecast"] - rec["forecast"]) < 1e-13


def test_native_local_rates():
    src = json.loads(b.sg.INPUT.read_text())["sources"][0]
    for row in src["settings"]:
        sector, order = b.sg.guide(src, row)
        u = b.sg.step(sector, order)
        data = b.observations(u)
        t = b.reconstruct(data)
        p = np.vdot(u[1:7], t) / 6
        np.testing.assert_allclose(t, p * u[1:7], rtol=0, atol=1e-13)
        unit = np.eye(8, dtype=complex)

        def end(r):
            x = np.zeros(8, complex)
            x[order] = r
            return sector.evolve(2, x)[order][1:7]

        for j in range(8):
            y = end(unit[j])
            for i, support in enumerate(b.SUPPORT):
                if j in support:
                    assert (
                        abs(abs(y[i]) ** 2 - data["sharp"][i][support.index(j)]) < 1e-13
                    )
                else:
                    assert abs(y[i]) < 1e-14
        for h, z in enumerate((1, 1j)):
            for j in range(7):
                y = end((unit[j] + z * unit[j + 1]) / np.sqrt(2))
                for i, support in enumerate(b.SUPPORT):
                    if j in support[:-1]:
                        assert (
                            abs(abs(y[i]) ** 2 - data["within"][i][support.index(j)][h])
                            < 1e-13
                        )
            for i in range(5):
                y = end(unit[b.SUPPORT[i + 1][0]])
                assert (
                    abs(abs(y[i] + z * y[i + 1]) ** 2 / 2 - data["between"][i][h])
                    < 1e-13
                )


def test_error_and_analyser():
    data = json.loads(b.OUT.read_text())
    rng = np.random.default_rng(405)
    for panel in data["panels"].values():
        raw = panel["raw"]
        for _ in range(12):
            change = {
                k: v + rng.choice([-b.EPS, b.EPS], size=np.shape(v))
                for k, v in raw.items()
            }
            held = b.read(b.reconstruct(change))
            assert held["period"] == panel["period"]
            assert abs(held["forecast"] - panel["forecast"]) < panel["angle_tolerance"]
    src = json.loads(b.sg.INPUT.read_bytes())["sources"][0]
    u = b.sg.step(*b.sg.guide(src, src["settings"][0]))
    raw = b.observations(u)
    u[1] *= np.exp(0.4j)
    spoiled = b.observations(u)
    for field in ("sharp", "within"):
        np.testing.assert_allclose(raw[field], spoiled[field], rtol=0, atol=1e-14)
    assert (
        abs(
            b.read(b.reconstruct(spoiled))["forecast"]
            - b.read(b.reconstruct(raw))["forecast"]
        )
        > 0.05
    )
    raw["between"][0] = [sum([raw["sharp"][i][0] for i in (0, 1)]) / 2] * 2
    with pytest.raises(ValueError, match="coherent"):
        b.reconstruct(raw)
