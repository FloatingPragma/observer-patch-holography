"""Compare the restricted interaction with the registered laboratory probes."""

from itertools import product
import json
from pathlib import Path

import numpy as np

from . import compatibility as c
from ... import cell, delivery, runner
from ...dynamics import Sector
from ...openwave.row_04 import local
from ..tie_code.study import signed, prefix, Q


def test_one_contact():
    for a, b, f in product(range(6), range(6), range(-2, 3)):
        args = (((0, 16),), {0: a, 16: b}, (f,))
        s, t = Sector(*args), c.SameBlock(*args)
        assert s.fluxes == t.fluxes and s.exterior == t.exterior
        if (a in (4, 5) and b in (1, 2, 3)) or (b in (4, 5) and a in (1, 2, 3)):
            np.testing.assert_allclose(
                t.hamiltonian, np.diag(s.electric), rtol=0, atol=1e-15
            )
        else:
            np.testing.assert_array_equal(t.hamiltonian, s.hamiltonian)


def test_colour_path():
    chart = local.check_chart()
    for tag in (2, 3):
        s = local.launch(chart, tag)
        t = c.SameBlock(
            s.edges, dict(zip(s.owners, s.initial, strict=True)), s.fluxes[0]
        )
        for layer in s.layers:
            np.testing.assert_array_equal(s._generator(layer), t._generator(layer))
        for n in local.COUNTS:
            actual = local.terminal(local.packet(t, n))
            for setting, law in local.terminal(local.packet(s, n)).items():
                np.testing.assert_array_equal(law, actual[setting])


def test_all_booked_responses(monkeypatch):
    expected = cell.route(2)
    monkeypatch.setattr(cell, "Sector", c.SameBlock)
    np.testing.assert_array_equal(cell.route(2), expected)
    result = delivery.run()
    runner.check(
        result, json.loads(Path(delivery.__file__).with_suffix(".json").read_bytes())
    )
    assert result["free_then_booked"]["rank"] == [10, 10, 12]


def test_calibration():
    data = c.read()
    runner.check(data, json.loads(Path(c.__file__).with_suffix(".json").read_bytes()))
    registered, within = (data["probes"][k] for k in ("registered", "within"))
    for row, spectator in zip(registered["occupied"], (1, 0), strict=True):
        trial = runner.bridge(spectator)["readings"]
        assert row["at_16_one"] == trial[1]["lower_at_16"]
        assert row["at_16_two"] == trial[2]["lower_at_16"]
    assert all(
        row["at_16_one"] == row["at_16_two"] == 0 and abs(row["field_gain_one"]) < 1e-14
        for row in within["occupied"]
    )
    assert registered["vacancy"] == within["vacancy"]
    assert (
        abs(within["vacancy"][0]["at_16_two"] - within["vacancy"][1]["at_16_two"])
        > 0.001
    )
    assert abs(registered["at_12_three_tags_235"][2] - 0.249880716) < 1e-9
    assert within["at_12_three_tags_235"][-1] == 0


def test_full_mixed_loss():
    # Independent two-level formula. Each crossed word has a unique precursor,
    # since parents always have exactly one weak member per triple.
    g = np.pi / 4
    for p in (0, 1):
        loss = 0
        for w, a in signed(p).items():
            i, j = w[2:4]
            if (i <= 3) == (j <= 3):
                continue
            f = prefix(w)[3]
            half_delta = ((f + Q[j] - Q[i]) ** 2 - f * f) / 216
            omega = np.hypot(g, half_delta)
            loss += a * a * (g * np.sin(omega) / omega) ** 2 / 7776
        z = c.first_matching(p, "registered")
        np.testing.assert_allclose(
            [loss, loss + 2 / 9],
            [z["wrong_weak_count"], z["total_miss"]],
            rtol=0,
            atol=2e-12,
        )
