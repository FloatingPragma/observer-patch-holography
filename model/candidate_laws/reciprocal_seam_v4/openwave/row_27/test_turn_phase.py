"""Compare to a direct colour experiment with the full contact generators."""

import json
from math import pi

import numpy as np
from scipy.linalg import expm

from . import turn_phase as t


def test_remote_word():
    ray = t.charts.booked_generators()[0, :3, :3]
    for k in t.QUARTERS:
        w = t.turn(k)
        np.testing.assert_allclose(w.conj().T @ w, np.eye(3), atol=1e-14, rtol=0)
        assert abs(np.trace(w @ ray) - (0.6 + 0.4 * 1j**k)) < 1e-14


def test_colour_replay():
    rows = json.loads(t.OUT.read_text())["trials"]
    s, _, launch, loc = t.cp.guide.open_guide(
        t.cp.guide.registration()["1235"], [3, 2], [1, 0]
    )
    gates = [expm(-1j * s._generator(layer)) for layer in s.layers]
    v = launch
    home = loc[:, 1] == 1
    rho = t.inputs()
    ray = np.linalg.eigh(t.charts.booked_generators()[0, :3, :3])[1][:, -1]
    for i in range(1, 10):
        step = gates[(i - 1) % 3]
        if i >= 8:
            j = 3 if i == 8 else 1
            row = rows["2" + str(j)]
            x = home[:, None] * v
            freq = np.einsum("hi,bij,hj->b", x, rho, x.conj()).real
            np.testing.assert_allclose(freq, row["ready"], rtol=0, atol=2e-14)
            x = step @ x
            later = gates[(i + 2) % 3] @ gates[(i + 1) % 3] @ gates[i % 3]
            for k, expected in zip(t.QUARTERS, row["joint"], strict=True):
                # Rotate without reading the respondent. Sum over all final colours.
                colour = np.tile(ray, (len(x), 1))
                colour[loc[:, j - 1] == 1] = t.turn(k) @ ray
                final = later[home] @ (x[:, :, None] * colour[:, None, :]).reshape(
                    len(x), -1
                )
                y = final.reshape(len(final), 20, 3)
                actual = np.einsum("hic,bij,hjc->b", y, rho, y.conj()).real
                np.testing.assert_allclose(actual, expected, rtol=0, atol=2e-14)
                # Read the far charge (unread result) on matched copies.
                remote = loc[:, j - 1] == 1
                branches = []
                for arm in (remote, ~remote):
                    tagged = later[home][:, arm] @ (
                        x[arm, :, None] * colour[arm, None, :]
                    ).reshape(arm.sum(), -1)
                    z = tagged.reshape(len(final), 20, 3)
                    branches.append(np.einsum("hic,bij,hjc->b", z, rho, z.conj()).real)
                np.testing.assert_allclose(
                    sum(branches), row["dephased"], rtol=0, atol=2e-14
                )
        v = step @ v


def test_fixed_traffic():
    data = t.report()
    saved = json.loads(t.OUT.read_text())
    ans = data["matched"]
    assert 0.0009167 < ans["delta_Q"] < 0.0009168
    np.testing.assert_allclose(
        ans["weights"], saved["matched"]["weights"], atol=1e-9, rtol=0
    )
    w = np.hypot(pi / 4, 1 / 216)
    p = (pi / 4 * np.sin(w) / w) ** 2
    for key, row in data["trials"].items():
        for label in row:
            np.testing.assert_allclose(
                row[label], saved["trials"][key][label], atol=2e-12, rtol=0
            )
        np.testing.assert_allclose(
            row["via_and_stay_per_ready"],
            [p**2 * (1 - p) ** (0 if key == "21" else 2), (1 - p) ** 4],
            rtol=0,
            atol=1e-14,
        )
        a, b, c, d = np.array(row["joint"])
        np.testing.assert_allclose(a + c, b + d, rtol=0, atol=2e-15)
        assert row["phase_change"][0] > 0 > row["phase_change"][1]
        assert abs(row["phase_change"][3]) > 0.004
        x = ans["trials"][key]
        assert abs(np.diff(x["ready"]).item()) < 1e-14
        assert abs(x["phase_change"]) > 2 * np.arcsin(
            np.sqrt(2) * 2e-7 / (0.8 * x["minimum_abs"])
        )
    assert ans["trials"]["21"]["phase_change"] < 0 < ans["trials"]["23"]["phase_change"]
