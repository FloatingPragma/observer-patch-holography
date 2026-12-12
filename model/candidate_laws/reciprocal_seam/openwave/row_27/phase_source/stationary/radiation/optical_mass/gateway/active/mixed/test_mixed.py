"""Two-exit, impulse, velocity and optical controls on mixed gateway selection."""

import json

import numpy as np
import pytest

pytest.importorskip(
    "science.gateway_clock.gateway", reason="Requires the Collider checkout"
)
pytestmark = pytest.mark.collider

from science.standing_beam import beam as ldc  # noqa: E402

from model.candidate_laws.reciprocal_seam.openwave.row_27.phase_source.stationary.radiation.optical_mass.gateway import (  # noqa: E402
    native,
)
from model.candidate_laws.reciprocal_seam.openwave.row_27.phase_source.stationary.radiation.optical_mass.gateway.active.mixed import (  # noqa: E402
    beam,
    response as r,
)


def test_inverted_word_and_pulses():
    d, z, basis = native.optics()
    link = 0.17
    x = np.kron(np.array([[0, np.exp(4j * link)], [np.exp(-4j * link), 0]]), np.eye(3))

    def turn(t):
        return np.eye(6) + np.expm1(-1j * t) * (np.eye(6) - x) / 2

    prep = d @ turn(np.pi / 2)
    start = np.vstack([basis, np.zeros_like(basis)])
    for n in (1, 2, 3, 4):
        theta = n * 0.817
        one = np.diag([np.exp(-1j * 0.817)] * 3 + [1] * 3)
        lap = np.linalg.matrix_power(one, n)
        for sign in (-1, 1):
            common = (2 - sign) * np.pi / 2
            full = (
                prep.conj().T
                @ lap.conj().T
                @ turn(common)
                @ z
                @ turn(r.H)
                @ z
                @ lap
                @ prep
                @ start
            )
            got = np.stack(
                [
                    basis.conj().T @ full[:3],
                    np.exp(4j * link) * basis.conj().T @ full[3:],
                ]
            )
            for i, s in enumerate((1, -1)):
                y, _ = r.exits(theta, sign * n, s)
                np.testing.assert_allclose(
                    got[:, i, i],
                    np.exp(-0.5j * (common + r.H)) * y,
                    rtol=0.0,
                    atol=2e-14,
                )
                np.testing.assert_allclose(got[:, i, 1 - i], 0, atol=1e-14)


def test_direct_gates_and_work():
    for t in r.PROGRAMS.values():
        variance = 0.071
        g = 0.04
        tm, _, b = r.change(g, variance, t)
        np.testing.assert_allclose(
            r.direct(t, g, variance), [tm / 18, -6 * r.H * b / 3], atol=2e-14, rtol=0.0
        )
        work = 0.0
        for q in t:
            d = r.exits(0.17, q, -1)[1]
            b = r.exits(0.17, q, 1)[1]
            work += (4 * q) ** 2 * (np.vdot(d, d) - np.vdot(b, b)).real
        np.testing.assert_allclose(
            work * r.H / (r.K * len(t)),
            r.calibration(t)["active_work"],
            atol=1e-14,
            rtol=0.0,
        )


def test_clock_light_signs():
    cases = json.loads((r.HERE / "readings.json").read_text())["cases"]
    prior = json.loads((r.a.HERE / "readings.json").read_text())
    for label in ("blank", "standing"):
        for idx, ref in enumerate(prior["readings"][label]):
            prev = cases["single_+1"][label][idx]["dx"]
            np.testing.assert_allclose(
                prev,
                [ref["per_draw_x"], ref["early_x"], ref["late_x"]],
                atol=5e-20,
                rtol=0.0,
            )
            for n in range(1, 5):
                a = cases[f"single_+{n}"][label][idx]
                b = cases[f"single_-{n}"][label][idx]
                for k in ("dx", "clock", "optical", "count_two"):
                    np.testing.assert_allclose(
                        a[k],
                        (-1 if k in ("dx", "clock") else 1) * np.array(b[k]),
                        atol=1e-20,
                        rtol=0.0,
                    )
            for pair in ("pair_3", "pair_4"):
                a = cases[pair][label][idx]
                assert a["dx"][0] < 0 and all(x > 0 for x in a["clock"] + a["optical"])
                assert all(x < 0 for x in a["count_two"])
            assert cases["same_work"][label][idx]["optical"][0] < 0
    for k in ("active_work", "standing_clock", "laps"):
        assert cases["same_work"]["calibration"][k] == cases["pair_3"]["calibration"][k]


def test_full_marker_readout():
    sites, psi = r.a.gate.packet()
    xy = sites + [32, 0]
    G = r.a.green(xy)
    v = r.a.passive.vs(xy)
    cases = json.loads((r.HERE / "readings.json").read_text())["cases"]
    for name, lag, idx in [
        ("pair_3", 128, 1),
        ("pair_3", 352, 2),
        ("pair_4", None, 0),
        ("same_work", None, 0),
    ]:
        tm = r.change(G[1:] if lag is None else G[lag], v, r.PROGRAMS[name])[0]
        if lag is None:
            tm = tm.mean(axis=0)
        d = np.conj(1j * tm * np.exp(-1j * r.H))
        dx = r.a.gate.drift(sites, psi, d)[1][0]
        forecast = r.a.gate.incoming(sites, psi, d.imag)[0]
        np.testing.assert_allclose(dx, forecast, atol=1e-16, rtol=0.0)
        np.testing.assert_allclose(
            dx / (9 * len(sites)),
            cases[name]["standing"][4]["dx"][idx],
            atol=5e-20,
            rtol=0.0,
        )


def test_individual_beam_events():
    # Held contacts at different locations/times. Launch and receiver are rows.
    points = np.array([[20, 0], [13, 12], [7, 21]])
    wt, wa = beam.weight(points)
    x, y, _ = ldc.transmit(np.zeros((568, 568)), beam.R, beam.T)
    kernel = r.a.green(
        np.stack([x, np.full_like(x, beam.R)], axis=1)[:, None, :] - points
    )
    source = beam.plane()
    for i, t in enumerate((99, 133, 170)):
        mark = np.zeros((beam.T + 1, len(x)))
        mark[t:] = kernel[: beam.T + 1 - t, :, i] * source[t, beam.R + points[i, 1]]
        z = ldc.compare((x, y, mark), beam.R, beam.WIDTH)
        np.testing.assert_allclose(
            [wt[t, i], wa[t, i]], [z["delay"], z["angle"]], atol=2e-14, rtol=0.0
        )
    data = json.loads((r.HERE / "beam.json").read_text())
    for rows in data["runs"].values():
        assert rows["pair_3"][0]["delay"] < 0 < rows["pair_3"][1]["delay"]
        for j in range(2):
            assert rows["pair_4"][j]["angle"] < 0 < rows["pair_4"][j]["delay"]
            assert rows["pair_3"][j]["angle"] < 0 < rows["same_work"][j]["angle"]


def test_independent_schedules():
    data = json.loads((r.HERE / "independent.json").read_text())
    other = json.loads((r.HERE / "readings.json").read_text())
    for name, rows in data["runs"].items():
        np.testing.assert_array_equal(rows[0]["release"], 0)
        x = rows[-1]
        ref = [case["dx"][0] for case in other["cases"][name]["blank"]]
        np.testing.assert_allclose(
            np.array(x["release"]) / (352 * 121), ref, atol=1e-20
        )
        np.testing.assert_allclose(
            x["per_pair"][0] * x["receiver_slots"] * x["source_slots"],
            x["paired"] - x["hand"],
            atol=1e-14,
        )
    a = data["runs"]["pair_4"][-1]
    assert a["bearing"] < 0 and a["endpoint"] < 0 < a["paired"]
    assert a["clock_at_launch"][1] > a["clock_at_launch"][0] > 0
    assert max(a["release"]) < 0
    assert (
        data["runs"]["same_work"][-1]["bearing"]
        > 0
        > data["runs"]["pair_3"][-1]["bearing"]
    )
