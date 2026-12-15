"""Independent price projectors, line powers and a coherence control."""

import json

import numpy as np

from . import action_balance as b
from . import action_bank as bank


def check_saved_readings(actual, saved):
    # The 589816-sweep mean delay converts a 1e-14 platform difference in
    # a Schur gap into ~6e-9 radians. Compare the complex line as a whole:
    # a tiny rotation moves the weak quadrature in proportion to the strong one.
    np.testing.assert_allclose(
        b.g.edge.decode(actual), b.g.edge.decode(saved), rtol=1e-8, atol=1e-13
    )


def test_single_port_sign_and_commutator():
    # Cover arbitrary coherences, including between the two nonzero outcomes.
    x = np.array([-1.0, 0, 1])
    v = np.array([1, 1j, 2 + 1j])
    rho = np.outer(v, v.conj()) / 7
    signed, raw, masked = b.first_scores(rho, x)
    np.testing.assert_allclose(signed, (np.diag(x) @ rho + rho @ np.diag(x)) / 2)
    diff = np.diag(x) @ rho - rho @ np.diag(x)
    slope = (raw - masked) / np.sin(0.5) + 2 * masked / np.sin(1)
    np.testing.assert_allclose(slope, -1j * diff, atol=1e-13)
    assert np.linalg.norm(raw / np.sin(0.5) + 1j * diff) > 0.1


def test_price_to_mode_comparison():
    saved = json.loads(b.OUT.read_text())
    data = b.report()
    assert data["manifest_sha256"] == saved["manifest_sha256"]
    assert list(data["port"]) == saved["port"] == [2964, 2996]
    assert data["reflection"] == [1, 1, 1]
    assert data["n_uniform"] == saved["n_uniform"] == [18, 65536]
    h, x, w, u, _ = b.apparatus()
    powers = abs(u.conj().T @ (x[:, None] * u)) ** 2
    gap = w[None, :] - w[:, None]
    assert min(np.diff(w)) > 0.00086
    for i, j, centre in b.LINES:
        sep = abs(np.angle(np.exp(1j * (gap - centre))))
        assert sep[i, j] < 5.1e-11
        sep[i, j] = np.inf
        assert sep.min() > 0.00039
    # Independently form the joint distribution of initial price and sweep mode.
    blocks = bank.projectors(h)
    values = np.trace(blocks @ h, axis1=1, axis2=2) / np.trace(blocks, axis1=1, axis2=2)
    joint = np.diagonal(u.conj().T @ blocks @ u, axis1=1, axis2=2).real / len(x)
    assert len(joint) == 16
    assert abs(joint[0].sum() - 1 / 66) < 1e-13
    price = 66 * values.real @ joint
    assert price[26] - price[25] < -0.179
    np.testing.assert_allclose(
        data["initial_price_means"], [price[[i, j]] for i, j, _ in b.LINES], atol=1e-10
    )
    for row, old in zip(data["weights"], saved["weights"], strict=True):
        beta = row["price_weight"]
        np.testing.assert_allclose(beta, old["price_weight"], atol=1e-9)
        check_saved_readings(row["readings"], old["readings"])
        weights = np.exp(-beta * values.real) @ joint
        independent = [powers[i, j] * weights[[i, j]] for i, j, _ in b.LINES]
        np.testing.assert_allclose(row["opposite_weights"], independent, atol=1e-13)
        np.testing.assert_allclose(row["log_ratios"], old["log_ratios"], atol=1e-10)
        assert min(np.ravel(independent)) > 3.3e-6
        assert abs(row["last_prediction"] - row["log_ratios"][-1]) < 1e-9
    _, low, high, cross = data["weights"]
    assert low["log_ratios"][0] > 0.6 and high["log_ratios"][0] > 0.59
    assert low["log_ratios"][-1] < -0.24 < 0.64 < high["log_ratios"][-1]
    assert abs(cross["log_ratios"][-1]) < 1e-9
    assert 2.58 < cross["price_weight"] < 2.59
    sharp = data["sharp_lowest"]
    check_saved_readings(sharp["readings"], saved["sharp_lowest"]["readings"])
    assert sharp["log_ratios"][0] < -0.22
    raw = b.g.edge.decode(sharp["readings"])
    ref = b.g.edge.decode(data["weights"][0]["readings"])
    inferred = abs(b.invert(raw) / b.invert(ref))
    np.testing.assert_allclose(
        inferred, saved["sharp_lowest"]["conditional"], atol=1e-10
    )
    np.testing.assert_allclose(
        inferred, [66 * joint[0, [i, j]] for i, j, _ in b.LINES], atol=1e-11
    )
    assert abs(b.invert(raw)).min() > 1.4e-7
    for row in data["phase_control"]:
        np.testing.assert_allclose(
            row["log_ratios"],
            [row["beta"] * gap[i, j] for i, j, _ in b.LINES],
            atol=1e-10,
            rtol=0,
        )
