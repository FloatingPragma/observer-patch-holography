"""Independent comparisons for the field response and occupation tests."""

import json
from math import comb

import numpy as np
from scipy.linalg import expm

from ...runner import check
from ..joint_field.vacuum import CHI, J, modes
from . import electric, floor


def test_sine_filter_and_error_budget():
    x = np.linspace(2 * np.arccos(15 / 16), 2 * np.pi / 3, 257)
    for n in (1, 4, 8, 16, 48):
        a = np.array(electric.weights(n), float)
        actual = np.sin(np.outer(x, 2 * np.arange(n) + 1)) @ a
        direct = np.sin(x) * sum(
            comb(2 * k, k) * (np.cos(x) ** 2 / 4) ** k for k in range(n)
        )
        np.testing.assert_allclose(actual, direct, atol=2e-14, rtol=0)
        assert max(abs(1 - actual)) <= max(abs(np.cos(x))) ** (2 * n) + 2e-14
    b = electric.bound(16, 0.001)
    assert b["tail"] + b["noise"] < 0.000068


def test_collider_response_without_collider_install():
    # Independent impulse synthesis from the calibrated free axes.
    r = json.loads((electric.HERE / "electric.json").read_bytes())
    _, s, _, _, _, _, v, rotation, _ = modes()
    f = v[s[:2]]
    k = (2 * CHI * J) ** 2
    impulse = np.array([((f * rotation**t) @ f.T).imag for t in range(195)])
    np.testing.assert_allclose(
        -k / (CHI * J) * impulse, r["response_changes"], rtol=0, atol=2e-12
    )
    g = electric.recover(r["response_changes"], 16)
    u = np.vstack([f * rotation**t for t in range(5)])
    np.testing.assert_allclose(g, k * u.conj() @ u.T, rtol=0, atol=8e-9)
    # Every response may have independent absolute error .001.
    corrupted = np.array(r["response_changes"])
    corrupted[1:] += 0.001
    diff = electric.recover(corrupted, 16) - g
    assert abs(abs(diff.real[0, 0]) - electric.bound(16, 0.001)["noise"]) < 1e-14
    assert abs(diff.imag).max() < 0.000028
    assert electric.margins() == r["positive_pivot_min"]


def test_three_stops_for_non_gaussian_vectors():
    # Complex amplitudes on a finite number basis, including correlated modes.
    rng = np.random.default_rng(332)
    unit = np.eye(5)
    a = np.diag(np.sqrt(np.arange(1, 5)), 1)
    op = np.array([np.kron(a, unit), np.kron(unit, a)])
    vec = np.zeros((5, 5), complex)
    vec[:-1, :-1] = rng.normal(size=(4, 4)) + 1j * rng.normal(size=(4, 4))
    vec = vec.ravel() / np.linalg.norm(vec)
    theta = np.array([0.41, 0.94])
    ss = np.array([4.0, 11.0])

    def sample(i, t):
        b = np.exp(-1j * theta[i] * t) * op[i]
        return ss[i] * np.linalg.norm((b + b.conj().T) @ vec) ** 2

    shots = np.array([[sample(i, t) for i in range(2)] for t in range(3)])
    exact = [np.linalg.norm(o @ vec) ** 2 for o in op]
    np.testing.assert_allclose(
        floor.occupations(shots, np.cos(theta), ss), exact, atol=1e-13, rtol=0
    )


def test_two_stops_and_non_gaussian_controls():
    r = floor.read()
    check(r, json.loads((electric.HERE / "floor.json").read_bytes()))
    np.testing.assert_allclose(
        r["minimum"]["link_a"][:2], r["imitation"]["link_a"][:2], atol=1e-12, rtol=0
    )
    assert r["imitation"]["link_a"][2] - r["minimum"]["link_a"][2] > 1
    _, s, _, _, _, _, v, _, _ = modes()
    f = v[s[0]] * (2 * CHI * J)
    key = r["control"]["line"] - 1
    a = np.diag(np.sqrt(np.arange(1, 11)), 1)
    z = expm(-1j * f[key] * (a + a.T)).diagonal() * np.exp(
        -(sum(f * f) - f[key] ** 2) / 2
    )
    np.testing.assert_allclose(
        z[:2], [r["control"][k] for k in ("coherent", "number_one")], atol=1e-12, rtol=0
    )
    assert abs((z[0] + z[2]) / 2 - r["control"]["zero_two_mixture"]) < 1e-12


def test_one_receiver_rejects_nonstationary_squeezing():
    _, s, _, _, _, _, v, r, _ = modes()
    h = floor.erase_sum(np.angle(r))
    assert len(h) == 879 and min(h) >= 0 and abs(sum(h) - 1) < 1e-12
    f = v[s[1]] * r ** np.arange(len(h))[:, None]
    # Arbitrary superposition of modes in a single squeezed combination.
    a = np.linspace(-1, 1, len(r)) + 1j * np.sin(np.arange(len(r)))
    a /= np.linalg.norm(a)
    w = f @ a
    for angle in (0, 1, 2):
        delta = 2 * (abs(w) ** 2 + np.sqrt(2) * np.real(w**2 * np.exp(1j * angle)))
        assert h @ delta > 0 and abs(h @ delta - 2 * (h @ abs(w) ** 2)) < 1e-12
    assert floor.single(np.angle(r), v[s[1]], 1024)["lowest"] > 0.00152


def test_finite_transfer_allowance_and_physical_kernel_perturbation():
    from . import predict

    r = json.loads((electric.HERE / "electric.json").read_bytes())
    p = json.loads((electric.HERE / "meter.json").read_bytes())
    check(electric.tolerance(), r["four_counts"])
    g = electric.recover(r["response_changes"], 48)
    idle = np.array(p["baseline"])
    # Small reduction in oscillator participation. This requires scaling both
    # parts of the kernel and leaves the angular band unchanged.
    change = 0.001 / np.max(np.abs(r["response_changes"]))
    g1 = (1 - change) * g
    allowance = r["four_counts"]
    assert np.max(abs((g1 - g).imag)) <= allowance["R"] + 1e-14
    assert np.max(abs((g1 - g).real)) <= allowance["N"]
    before = predict.compare(g, CHI, idle, 4, 5)
    after = predict.compare(g1, CHI, idle + 0.001, 4, 5)
    shift = max(np.max(abs(np.array(before[key]) - after[key])) for key in before)
    assert 1e-8 < shift < allowance["action"]
    assert before["uniform"][0] + allowance["with_cutoff"] < 0.33013
