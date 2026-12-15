"""Replay in physical holder order, altered laws and a direct entropy comparison."""

import json

import numpy as np
from . import pair_ruler as r
from ..row_27 import dispersion_survey

DATA = json.loads(r.OUT.read_bytes())
PARENT = json.loads(r.six.OUT.read_bytes())


def impulse():
    return (
        np.array(DATA["impulse_real"]) + 1j * np.array(DATA["impulse_imag"])
    ) / DATA["amplitude_denominator"]


def test_replay():
    assert r.report() == DATA
    assert (
        DATA["chart"]["manifest_sha256"]
        == "c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6"
    )
    assert DATA["chart"]["holders"] == list(r.six.PATH)


def test_other_detectors():
    u = impulse()
    for t, native in enumerate(dispersion_survey.visits(DATA["chart"]), 1):
        # Eliminate a common electric phase, not a phase per sender.
        a, b = u[t], native
        assert abs(np.vdot(a, b) / 6) > 1 - 1e-12
        np.testing.assert_allclose(b, a * np.vdot(a, b) / 6, rtol=0, atol=2e-13)
    for name, row in DATA["readings"].items():
        other = PARENT["trials"]["dephased" if name == "uniform" else name]
        d = np.array(row["moments_per_step_times_12"]) / 12
        np.testing.assert_allclose(
            d, np.array(other["moments"]) / PARENT["unit"], rtol=0, atol=1e-10
        )
        np.testing.assert_allclose(
            d * np.log(2) / (2400 * np.arange(1, 4)),
            np.array(other["local_entropy_slopes"]) / PARENT["unit"],
            rtol=0,
            atol=1e-10,
        )


def test_binary_to_wave():
    d = DATA["product_denominator"]
    u = impulse()
    for row in DATA["readings"].values():
        early = np.array(row["early"]) / d
        h = [(early, np.array(v["cross"]) / d) for v in row["visits"]]
        k, beta, _ = r.coefficients(h)
        # Same common response including the two end waits.
        lap = np.diff(r.six.EYE, axis=0)
        np.testing.assert_allclose(
            k, (2 * r.six.EYE - lap.T @ lap) / np.sqrt(2), rtol=0, atol=1e-14
        )
        assert abs(beta - r.ALPHA) < 1e-14
        np.testing.assert_allclose(r.predict(h, 8), u, rtol=0, atol=1e-14)
        assert abs(r.predict(h, 1, False)[1, 1, 2] - u[1, 1, 2]) > 0.99
        assert row["visits"][0]["sin_squared"] == [0.5, 0.5]
        assert row["visits"][1]["sin_squared"] == [0.5, 0.5, 0.5]
    c = DATA["controls"]
    assert c["angle_pi_over_six"]["sin_squared"] == [0.25, 0.25]
    assert c["hold_288"]["partner"] == [288, 291, 481, 290, 480, 483]
    assert (c["three_marker_score"], c["three_marker_polynomial"]) == (7.0, 4.0)


def test_permuted_holders_and_noise():
    # Less than 1/36 error in any one comparison suffices.
    rng = np.random.default_rng(7)
    row = DATA["readings"]["middle"]
    for visit in row["visits"]:
        for _ in range(30):
            order = rng.permutation(6)

            def noisy(a):
                return np.array(a)[np.ix_(order, order)] / r.DENOM + rng.uniform(
                    -0.0277, 0.0277, (6, 6)
                )

            ids = np.array(r.six.PATH)[order]
            partner, _ = r.match(
                noisy(row["early"]), noisy(row["early"]), noisy(visit["cross"])
            )
            assert np.array_equal(ids[partner], np.array(visit["partner"])[order])


def test_input_and_local_charge():
    rng = np.random.default_rng(10)
    m = rng.normal(size=(6, 6)) + 1j * rng.normal(size=(6, 6))
    x = m + m.conj().T
    np.fill_diagonal(x, 0)
    rho = r.read_source(x)
    np.testing.assert_allclose(rho, x, rtol=0, atol=3e-15)
    for name, row in DATA["readings"].items():
        delta = np.array(row["signed_input_times_1536"]) / 1536
        u = impulse()
        current = r.local_charge(u, delta) / r.STEP
        for t, q in enumerate(current, 1):
            np.testing.assert_allclose(
                q, np.array(row["density_per_step_times_12"]) / 12, rtol=0, atol=3e-15
            )
            profile = r.six.scores(u[t] @ delta @ u[t].conj().T, 1 - t % 2)[0]
            np.testing.assert_allclose(q, profile / r.STEP, rtol=0, atol=3e-15)
    # Constant pulse is unchanged, despite the on-site term in the action.
    v = np.ones((6, 6)) / 6
    assert abs(r.local_charge(impulse(), v)).max() < 2e-15
