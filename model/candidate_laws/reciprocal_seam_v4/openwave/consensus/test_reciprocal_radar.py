"""Check reciprocal timing, the full coherent effect and both radius limits."""

import json
from pathlib import Path

import numpy as np

from . import reciprocal_radar as r


def test_replay():
    saved = json.loads(Path(r.__file__).with_suffix(".json").read_bytes())
    r.check(r.read(), saved)
    records = saved["trials"]
    for label, x in (("minus", 15), ("reference", 16), ("plus", 17)):
        rec = records[label]
        for rates in rec["sender"].values():
            echo = rates[1][-1] - rates[0][-1]
            assert abs(4 * echo + 1 / 3 - x / 52) < 1e-13
            assert abs(echo) > 15 * r.EPS
        assert abs(rec["coherent"]["mean_odd"] - (x + 16) / 104) < 1e-13
    for label, delta in (("reference", 0), ("hidden", 3 / 80)):
        c = records[label]["coherent"]["contrasts"]
        np.testing.assert_allclose(
            c, [1 / 39 + delta, 1 / 39 + delta / 2], atol=1e-14, rtol=0
        )
    # Sharp envelope. Each measure has identical integrals from the two ends.
    scale = 2 * np.pi * saved["g"]
    slope = np.log(9 / 8)
    lo, hi = saved["segment_radius_ratio"]
    assert abs(lo * scale * 3 / 4 - slope) < 1e-14  # midpoint
    assert abs(hi * scale / 2 - slope) < 1e-14  # two endpoints
    assert saved["segment_residual_at_unit_ratio"] > 2.34


def test_reply_on_entangled_inputs_and_flight_length(monkeypatch):
    visits = r.a.layer_matrices()
    gen = np.random.default_rng(41928)
    vec = gen.normal(size=27) + 1j * gen.normal(size=27)
    rho = r.a.project(vec / np.linalg.norm(vec))
    for holder in (12, 16):
        for key in range(3):
            # Project the three answers individually, with a different
            # correcting permutation on each outcome.
            kraus = [r.local(np.outer(np.eye(3)[key], b), holder) for b in np.eye(3)]
            explicit = sum(r.evolve(k, rho) for k in kraus)
            np.testing.assert_allclose(
                explicit, r.reply(rho, holder, key), atol=1e-15, rtol=0
            )
    # Check intervening visits. Their number cannot be inferred from
    # the terminal rate because the rim sends a stored classical answer.
    calls = []
    evolve = r.evolve

    def traced(u, trial):
        calls.append(0 if np.allclose(u, visits[0]) else 1)
        return evolve(u, trial)

    monkeypatch.setattr(r, "evolve", traced)
    for delay in (0, 1):
        calls.clear()
        rates = r.survey(rho, visits, 12, delay)
        expected = [1, 0] * (1 + delay)
        length = 1 + 6 * len(expected)
        for k in range(0, len(calls), length):
            assert calls[k + 1 : k + length] == expected * 6
        assert len(rates[0]) == 4 + 2 * delay


def multiply(m, n):
    # Gaussian integer pairs for a+bω, with ω² = −1−ω.
    a, b = m
    c, d = n
    return np.array([a @ c - b @ d, a @ d + b @ c - b @ d])


def effect(u, p):
    a, b = u.conj().transpose(0, 2, 1)
    return multiply((a - b, -b), multiply(p, u))


def rays():
    # Numerators 3M. No rounded roots of unity.
    for b in np.eye(3):
        yield np.array([3 * np.outer(b, b), np.zeros((3, 3))])
    roots = np.array([[1, 0], [0, 1], [-1, -1]])
    t = np.arange(3)
    for j in range(3):
        for k in range(3):
            s = j * t * t + k * t
            yield roots[(s[:, None] - s) % 3].transpose(2, 0, 1)


def test_exact_both_effects():
    eye = np.array([np.eye(27), np.zeros((27, 27))])
    words = np.arange(27).reshape(3, 3, 3)
    a, b = (eye[:, words.swapaxes(j, j + 1).ravel()] for j in (1, 0))
    u, w = eye + 1j * a, eye + 1j * b
    forward, back = (np.zeros_like(eye, dtype=complex) for _ in range(2))
    for ray in rays():
        src = np.array([np.kron(np.eye(3), np.kron(m, np.eye(3))) for m in ray])
        rim = np.array([np.kron(np.eye(9), m) for m in ray])
        for sign, phase in ((-1, 1), (1, 1j)):
            first = multiply(u, 3 * eye + (phase - 1) * src)
            forward += sign * effect(first, rim)
            for z, coeff in ((1, 1), (-1, 1), (1j, -2)):
                after = multiply(3 * eye + (z - 1) * rim, first)
                last = multiply(u, multiply(w, after))
                back += coeff * sign * effect(last, src)
    # Twelve settings cancel the denominator 12 of the target effects.
    np.testing.assert_array_equal(forward, (eye - 3 * a) * 2 * 3**3)
    np.testing.assert_array_equal(back, (2 * eye - 3 * (a + b)) * 8 * 3**5)
