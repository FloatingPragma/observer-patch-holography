"""Audit the stopping decision, independence claim and spectral inversion."""

from itertools import product
import json
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from ..return_vote import law
from . import audit, drive, inverse, ratio, read, run, stopping


def test_return_certificate_and_passage():
    order = tuple(range(5))
    forward = {i: (i + 1) % 5 for i in order}
    for incoming in product([-1, 1], repeat=5):
        for crossing in product([-1, 1], repeat=5):
            seen = []

            def listen(origin, a, b):
                if origin == 0:
                    seen.append((a, b))

            choices, totals, _ = law.circuit(
                order, forward, dict(enumerate(incoming)), crossing, on_hop=listen
            )
            assert seen == list(forward.items())
            success = bool(choices[0] and stopping.unanimous(totals[0]))
            assert success == all(
                incoming[j] == incoming[i] * crossing[i] for i, j in forward.items()
            )
            if success:
                assert tuple(choices.values()) == incoming


def test_geometric_sum_in_actual_columns():
    # A matrix resolvent on the real port contrasts, with no eigenbasis.
    p = read.forecast(0)[0][0]
    opposite = run.read.opposite
    reverse = p[:, :, list(opposite)]
    m = (p - reverse) / 2 + np.sqrt(5) * ((p + reverse) / 2 - 1 / 12)
    turn = expm(5 * (read.instrument.P - read.instrument.phi) * drive.D[0, :12, :12])
    for rate in inverse.RATES.values():
        summed = np.linalg.solve(np.eye(12) - (1 - rate) * turn, rate * turn)
        body = m @ summed.T
        reflected = body[:, :, list(opposite)]
        predicted = (
            1 / 12 + (body - reflected) / 2 + (body + reflected) / (2 * np.sqrt(5))
        )
        observed = inverse.law(rate)
        np.testing.assert_allclose(observed, predicted, rtol=0, atol=2e-14)
        recovered = np.einsum("uvx,xij->uvij", observed, inverse.INVERSE)
        np.testing.assert_allclose(
            recovered, inverse.gamma(rate) * inverse.PREP, rtol=0, atol=2e-14
        )


def test_full_follow_up():
    for size in stopping.SEEDS:
        first, *following = stopping.trial(size, 23244509)
        earlier = stopping.local(first["journal"][0], first["slots"])
        assert len(earlier) == 3 * size
        for doc in following:
            last = stopping.local(doc["journal"][0], doc["slots"])
            assert set(last) == set(earlier)
            for corner, (keys, _) in run.booking(size).items():
                assert all(
                    last[key] != run.read.opposite[last[keys[i - 1]]]
                    for i, key in enumerate(keys)
                )


def test_equal_marginals_and_joint_cost():
    # Integrate out the two other directions on the first ring.
    g = read.X @ read.X.T
    weights = (1 + g[:, :, None] / 3) * (1 + g[None, :, :] / 3) * (1 + g[:, None, :])
    weights[abs(weights) < 1e-14] = 0.0
    weights /= weights.sum()

    def marginal(k):
        return np.einsum("puv,puvx->x", weights, k)

    def cost(k):
        log_ratio = np.log(12 * k, out=np.zeros_like(k), where=k > 0)
        return np.sum(weights[:, :, :, None] * k * log_ratio)

    kernels = []
    for rate in inverse.RATES.values():
        kernel = np.zeros((12,) * 4)
        law_at_zero = inverse.law(rate)
        for p, u, v in product(range(12), repeat=3):
            i, j, turn = audit.align(p, u, v)
            kernel[p, u, v] = law_at_zero[i, j, list(turn)]
        np.testing.assert_allclose(marginal(kernel), 1 / 12, atol=2e-14, rtol=0)
        alternative = kernel.copy()
        for p in range(12):
            assert weights[p, p, p] > 0 and abs(kernel[p, p, p, p] - 0.25) < 1e-14
            m = kernel[p, p, p] > 0
            assert np.count_nonzero(m) == 11
            alternative[p, p, p] = m / 11
        np.testing.assert_allclose(marginal(alternative), 1 / 12, atol=2e-14, rtol=0)
        assert cost(alternative) < cost(kernel) - 1e-4
        kernels.append(kernel)
    assert np.max(abs(kernels[0] - kernels[1])) > 0.05


def test_measurements():
    data = json.loads(Path(__file__).with_name("stopping.json").read_bytes())
    f = inverse.gamma(inverse.RATES["majority"])
    g = inverse.gamma(inverse.RATES["unanimous"])
    np.testing.assert_allclose(f / (16 - 15 * f), g, atol=1e-14)
    lo, hi = ratio.bounds(data["20"]["panels"])
    assert 4.67 < lo < 16 < hi < 1073
    lo, hi = ratio.bounds(data["80"]["panels"])
    assert 1.25 < lo < 16 and hi is None
    for size, seeds in stopping.SEEDS.items():
        for arm in stopping.ARMS:
            panel = data[str(size)]["panels"][arm]
            checked = inverse.grade(panel["counts"], arm, panel["neighbours"])
            assert panel["n"] == checked["n"] == 12 * len(seeds)
            for name in ("alternate", "uniform", "stopped", "once"):
                assert checked[name]["forbidden"] == panel[name]["forbidden"]
                np.testing.assert_allclose(
                    checked[name]["finite_log_ratio"],
                    panel[name]["finite_log_ratio"],
                    atol=1e-7,
                )
            for old, new in zip(panel["modes"], checked["modes"], strict=True):
                for key in ("real", "imag", "radius", "min_mean", "prediction"):
                    np.testing.assert_allclose(old[key], new[key], atol=1e-8)
                assert old["inside"] == new["inside"]
                assert old["excludes_fixed"] == new["excludes_fixed"]
