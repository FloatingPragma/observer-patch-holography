"""Check the local algebra, full marked channels and a coherent control."""

import math
from fractions import Fraction
from pathlib import Path

import numpy as np
import pytest

from ... import candidate as law
from ..radar import generate
from . import line, reader, renewal


def test_native_ready_gap_and_phase_cost():
    assert law.BETA == 1 / 16 and law.MINIMUM2 == 6
    sim = generate.opening(0)
    for halves in (0, 1, 2, 100, 1000):
        sim.reserve2[0] = 6 + halves
        p, (r, w) = sim.readiness_amplitudes(sim.store_levels(0))
        c = -math.expm1(-(3 + halves / 2) / 16)
        cost = line.limit(halves)
        assert cost * (cost - 128 * c) >= 20 * c
        gap = np.abs(np.log(p[:, None] / p))
        z = r[:, None] * r.conj()
        loss = 0.5 * ((np.sqrt(p)[:, None] - np.sqrt(p)) ** 2 + (w[:, None] - w) ** 2)
        np.testing.assert_allclose(np.abs(np.angle(z)), gap, atol=1e-14)
        # Repeated scores give identical instruments. Check every nonzero gap.
        nz = gap > 0
        assert np.min(gap[nz]) >= 1 / 16 - 1e-14
        assert np.all((abs(z) * gap**2)[nz] <= (8 * c * loss)[nz] * (1 + 1e-12))
    # Rational sufficient constants in the proof, with c <= 1/5 or c <= 1.
    for cost, c in [(26, Fraction(1, 5)), (129, Fraction(1))]:
        assert cost * (cost - 128 * c) >= 20 * c
    assert Fraction(1, 2) + Fraction(6, 165) == Fraction(59, 110)


def test_quiet_turn_in_thermal_coordinates():
    # Build the two-hand comparison directly on a noncommuting test matrix.
    # A sandwich with the full probability instead of its fourth root fails.
    sim = generate.opening(0)
    p, (r, _) = sim.readiness_amplitudes(sim.store_levels(0))
    q, (s, _) = sim.readiness_amplitudes(sim.store_levels(1))
    weight = np.kron(p, q)
    ref = np.kron(*(np.exp(-law.SCORES / 16),) * 2)
    a = np.kron(r, s)
    phase = a / np.abs(a)
    rng = np.random.default_rng(108)
    x = rng.normal(size=(25, 25)) + 1j * rng.normal(size=(25, 25))

    def both(y, b):
        return b[:, None] * y * b

    for port in np.unique(sim.mesh.port):
        u = law.pulse(int(port), np.pi / 6)
        pair = np.kron(u, u.conj().T)
        phases = np.angle(np.linalg.eigvals(pair))
        assert np.cos(phases[:, None] - phases).min() >= -0.5 - 1e-12

        def quiet(y):
            return (pair @ y @ pair.conj().T + pair.conj().T @ y @ pair) / 2

        actual = both(a.conj()[:, None] * quiet(both(x, ref**-0.25)) * a, ref**0.25)
        before = quiet(both(x, weight**0.25))
        predicted = both(phase.conj()[:, None] * before * phase, weight**0.25)
        np.testing.assert_allclose(actual, predicted, rtol=0, atol=5e-14)


@pytest.mark.parametrize("home", [0, 12, 13])
@pytest.mark.parametrize("tick", [False, True])
def test_one_spare_spectrum_and_payment(home, tick):
    readings, radius = line.audit(home, tick)
    assert 0.980 < radius < 0.984
    # Compare the first forecast with an independent outgoing-payment count.
    d, q = renewal.calibration()
    lower = 3 / (np.exp(3 / 16) + 2 * np.exp(2 / 16))
    here = lower * q / d if home == 13 else q
    partners = sum(lower if j == 13 else d for j in reader.arms(home))
    expected = 1 - 2 * partners * (1 if tick else here) / 165
    assert readings[1] == pytest.approx(expected, abs=2e-13, rel=0)
    # Check the published table as well as the underlying calculation.
    clock = "Ready" if tick else "Questions"
    prefix = f"| {home} | {clock} |"
    rows = Path(__file__).with_name("LINE.md").read_text(encoding="utf-8").splitlines()
    (row,) = (r for r in rows if r.startswith(prefix))
    shown = [float(x) for x in row.removeprefix(prefix).strip("|").split("|")]
    assert shown == pytest.approx([readings[n] for n in (1, 16, 64)], abs=5e-7, rel=0)
    assert readings[64] < readings[16] < readings[1]
    if home == 0 and tick:
        assert readings[64] == pytest.approx(0.21173666797659, abs=2e-12, rel=0)
    if home == 13 and not tick:
        assert readings[64] == pytest.approx(0.24881235004334, abs=2e-12, rel=0)


def test_undisturbed_phase_fails_finite_record_bound():
    # Equal weight ensemble of two signs, with the phase conditioned on that
    # sign and a fresh binary detector. All outcomes enter. This supplied
    # rotation is deliberately outside Duet's measured-phase rule.
    n = 65536
    angle = 1 / 16
    phase = angle * np.arange(n)
    signal = np.cos(phase)
    score = abs(np.mean(signal * np.exp(-1j * phase)))
    assert score > 0.499
    assert line.average(100, angle, n) < 0.064
    assert line.average(1, angle, n) < 0.014
    assert 0.7856 < line.cycle(1, angle) < 0.7857
    assert 0.9524 < line.cycle(2, angle) < 0.9526
    with pytest.raises(ValueError):
        line.average(1, 0, n)
    with pytest.raises(ValueError):
        line.cycle(-1, angle)


def test_exact_reversal_and_upper_control():
    from . import recovery

    data = recovery.audit()
    assert data["D"]["counts"] == dict(
        questions=1300, ticks=726, turns=72, moves=59, end=16
    )
    assert data["T"]["counts"] == dict(
        questions=3071, ticks=1263, turns=124, moves=89, end=2
    )
    np.testing.assert_allclose(data["D"]["codes"]["01"], [1, 1], rtol=0, atol=2e-13)
    for code, expected in [("01", 0.07641606), ("02", 0.49389226), ("12", 0.17263328)]:
        fidelity, chance = data["T"]["codes"][code]
        assert abs(chance - expected) < 1e-8
        assert abs((2 * fidelity - 1) ** 2 - chance * (2 - chance)) < 1e-13
    # The first move includes a native sharp reading on the displaced single.
    rows = recovery.archive()
    for arm in ("T", "D"):
        n = next(i for i, row in enumerate(rows[arm], 1) if len(row) > 4)
        recovery.replay(rows[arm][:n], arm == "D")
    assert recovery.turns_for(20, 0.01) == 108546444


def test_common_upper_clock_is_scalar():
    turns = [law.pulse(port, np.pi / 6)[3:, 3:] for port in (0, 1)]
    assert all(abs(np.trace(u)) > 1 for u in turns)
    eye = np.eye(2)
    constraints = np.vstack([np.kron(eye, u) - np.kron(u.T, eye) for u in turns])
    assert np.linalg.matrix_rank(constraints, tol=1e-12) == 3
    phase = np.diag([1, np.exp(1j / 16)])
    split = np.kron(eye, phase)
    for u in turns:
        transport = np.kron(u, eye)
        np.testing.assert_allclose(transport @ split, split @ transport, atol=1e-13)
    assert any(np.linalg.norm(u @ phase - phase @ u) > 0.01 for u in turns)


def test_product_truncation_with_an_entangled_input():
    # Each pair branch is a product even when the outcome changes the
    # subsequent turns. Test the positive-operator tail estimate explicitly.
    sim = generate.opening(0)
    local = []
    for h in (0, 1):
        _, data = sim.readiness_amplitudes(sim.store_levels(h))
        local.append([np.diag(d[:3]) for d in data])
    port = int(sim.mesh.port[0])
    turn = law.pulse(port, np.pi / 6)[:3, :3]
    full = np.zeros((9, 9), complex)
    tail = full.copy()
    ceiling = full.copy()
    psi = np.eye(3).ravel() / math.sqrt(3)
    distance = 0.0
    for i, a in enumerate(local[0]):
        for j, b in enumerate(local[1]):
            left, right = (turn @ a, turn.conj().T @ b) if i + j == 0 else (a, b)

            def first(x):
                u, s, v = np.linalg.svd(x)
                return np.outer(u[:, 0], v[0]) * s[0]

            m = np.kron(left, right)
            kept = np.kron(first(left), first(right))
            e = m - kept
            full += m.conj().T @ m
            tail += e.conj().T @ e
            assert np.linalg.norm(kept.conj().T @ e) < 1e-13
            for t in (np.kron(left - first(left), right), np.kron(left, right - first(right))):
                ceiling += t.conj().T @ t
            p = m @ psi
            q = kept @ psi
            distance += (
                np.linalg.norm(np.outer(p, p.conj()) - np.outer(q, q.conj()), ord="nuc")
                / 2
            )
    np.testing.assert_allclose(full, np.eye(9), rtol=0, atol=1e-13)
    assert np.linalg.eigvalsh(ceiling - tail).min() > -1e-13
    assert distance <= np.sqrt(np.vdot(psi, tail @ psi).real) + 1e-13
