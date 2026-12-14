"""Raw terminal arms, exact gaps and an admissible synthetic control."""

from fractions import Fraction as F
import json

import numpy as np
import pytest

from . import volume_controls as v

DATA = json.loads(v.OUT.read_bytes())


def test_replay_and_exact_signs():
    row = v.read()
    assert row == DATA
    assert row["inner_signed_3_Y"] == 0
    for key in ("odd_then_odd", "match_4"):
        assert F(row[key]["X"]) > F(".00009") and F(row[key]["Y"]) < -F(".00007")
    assert all(F(item["remaining_gap"]) > F(".0000023") for item in row["end_signals"])
    closest = min(row["end_signals"], key=lambda x: F(x["remaining_gap"]))
    assert closest["stop"] == 12
    assert F(closest["X"]) > F(".0001") and F(closest["Y"]) < -F(".00002")
    # A response constructed from the calibrated modular differences can pass.
    _, entries = v.volume_direction.inputs()
    for k in [1, 7, 100]:
        u, h, a, b, y = [w - k * m for m, w in entries.values()]
        x = h - F(3, 20) * u
        z = a - F(129, 200) * b
        assert x > y > 0 and F("6.7") < z / x < F("9.5")
        with pytest.raises(AssertionError):
            v.check_gap(x, z)


def test_explicit_exposure_and_pair_history():
    bank = json.loads(v.cost_history.OUT.read_bytes())
    for key, trial in bank["trials"].items():
        if key == "reference":
            continue
        p = trial["rates"][8] - bank["trials"]["reference"]["rates"][8]
        nested = json.loads(v.cost_history.ns.OUT.read_bytes())
        assert abs(p - nested["differences"][key][6]) <= 1
    # Evolve each calibrated phase separately with actual complex gates.
    # Evaluating the terminal projector at several delays represents fresh copies.
    (ref, *_), gates = v.local_variations.src.o.model()
    ids = np.arange(243)
    for key, rho in zip(("A", "B", "reference"), (*v.mixed(), ref), strict=True):
        arms = []
        for sign in (-1, 1):
            phase = np.exp(sign * 1j * np.pi / 6 * (ids < 81))
            m = phase[:, None] * rho * phase.conj()[None, :]
            raw = []
            for step in range(24):
                gate = gates[step % 2]
                m = gate @ m @ gate.conj().T
                if step % 2:
                    raw.append(m.diagonal()[::3].sum().real)
            arms.append(np.array(raw))
        expected = (
            [row[key] for row in DATA["end_signals"]]
            if key != "reference"
            else json.loads(v.pulse.OUT.read_bytes())["readings"][key]["signed_even"][
                1:
            ]
        )
        assert abs(arms[1][0] - arms[0][0]) < 1e-12
        np.testing.assert_allclose(
            (arms[1] - arms[0])[1:], np.array(expected) / v.UNIT, rtol=0, atol=6e-11
        )
