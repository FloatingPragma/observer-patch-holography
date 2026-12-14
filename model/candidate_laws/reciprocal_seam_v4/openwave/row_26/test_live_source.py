"""An integer stationary identity and independent work and entropy checks."""

import json

import numpy as np

from . import live_source as m


def test_stationary_certificates():
    # Integer Gaussian numerators. Fix the population, then use colour reversal.
    ident = np.eye(32, dtype=int)
    swaps = m.o.swaps(2)
    odd2 = [ident - swaps(j, j + 1).astype(int) for j in range(4)]
    v2 = [2 * ident - (1 + 1j) * p for p in odd2]
    f16 = v2[1] @ v2[3] @ v2[0] @ v2[2]
    e, i, j, k = odd2

    def q56(a, b):
        return 8 * odd2[b] + 12 * odd2[a] + 2 * v2[a].conj().T @ odd2[b] @ v2[a]

    residuals = [
        e - k,
        i - j,
        q56(0, 1) - 16 * e - 12 * i,
        q56(2, 1) - 4 * e - 24 * i,
        q56(2, 3) - 16 * e - 12 * i,
    ]
    for count in range(3):
        mask = np.array([n.bit_count() == count for n in range(32)])
        idx = np.ix_(mask, mask)
        f = f16[idx]
        # Compute over integers, retaining complex128 only when exactly integral.
        power = np.eye(len(f))
        columns = []
        for _ in range(len(f)):
            assert np.max(abs(power)) <= 16**9
            for r in residuals:
                assert np.max(abs(r)) < 100
                assert np.trace(r[idx] @ power) == 0
            columns.append(power[:, 0])
            power = power @ f
        z = np.array(columns)
        assert np.array_equal(z, z.round())
        a = (z.real + 2 * z.imag).astype(np.int64) % 5
        for col in range(len(a)):
            pivot = col + np.flatnonzero(a[col:, col])[0]
            a[[col, pivot]] = a[[pivot, col]]
            a[col:] = (a[col:] * a[col, col] - a[col:, col, None] * a[col]) % 5
            # Pivot row is consumed. All remaining rows have a zero here.


def test_replay_and_active_signs():
    data = json.loads(m.OUT.read_bytes())
    assert m.read() == data
    for right in (False, True):
        np.testing.assert_allclose(
            3 * np.eye(9) - 4 * m.repeat_effect(right), m.o.patch.a.ODD, atol=2e-14
        )
    trials = data["trials"]
    second = trials["second_harmonic"]
    errors = np.array(second["isolated_formula"]) - second["measured"]
    assert errors[0] == 0 and min(errors[1:]) / m.UNIT > 0.0084
    failed = trials["odd_second_link"]
    assert (failed["measured"][0] - failed["two_repeats"][0]) / m.UNIT > 0.32


def test_entropy_and_cost():
    states, (a, b) = m.inputs()
    ref = states["reference"]
    s, weights = m.o.patch.prepare()
    odds = [np.eye(243) - m.o.swaps(3)(j, j + 1) for j in range(4)]
    cost = (odds[0] + odds[2] + a.conj().T @ (odds[1] + odds[3]) @ a) * np.pi / 8
    data = json.loads(m.OUT.read_bytes())["trials"]
    eigen, v = np.linalg.eigh(ref)
    keep = eigen > 1e-10
    for name, rho in states.items():
        delta = rho - ref
        assert np.linalg.norm(v[:, ~keep].conj().T @ rho) < 1e-12
        assert np.linalg.eigvalsh(rho).min() > -1e-12
        record = data[name]
        assert (
            abs(np.trace(rho @ cost) - record["active_radians_per_count"] / m.UNIT)
            < 6e-11
        )
        whole = -np.log(eigen[keep]) @ np.diag(v[:, keep].conj().T @ delta @ v[:, keep])
        assert abs(whole - record["whole_entropy_slope"] / m.UNIT) < 6e-11
        if name in ("odd_second_link", "same_triples"):
            continue
        assert np.linalg.norm(b @ a @ rho @ a.conj().T @ b.conj().T - rho) < 1e-13
        dh = -m.branch_meter(delta) @ np.log(weights / m.o.patch.RANKS)
        active = np.trace(delta @ cost).real
        assert abs(dh @ [5, 2, 5] / 12 - s * active / (np.pi / 2)) < 2e-13
        if name == "second_harmonic":
            assert dh[0] < 0 < dh[1] and active < -0.049 and whole.real > 0.143
        if name == "uniform":
            assert active > 0.263 and whole.real > 0.551
