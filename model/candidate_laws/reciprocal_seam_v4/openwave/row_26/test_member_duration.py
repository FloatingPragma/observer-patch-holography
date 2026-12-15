"""Independent readings with intact sector, finite rates and untuned delay control."""

import json

import numpy as np
import pytest
from scipy.linalg import expm

from ...dynamics import RATE, WORK_PER_PHASE
from . import member_duration as m
from . import member_price

TOL = 1.0e-9


def test_receipt():
    assert m.report() == json.loads(m.OUT.read_text())


def costs(sector, v):
    ans = []
    for _ in range(2):
        total = 0.0
        for layer in sector.layers:
            total += sector.work(v, layer)["total"] / WORK_PER_PHASE
            v = expm(-1j * sector._generator(layer)) @ v
        ans.append(total / len(sector.layers))
    return np.array(ans)


@pytest.mark.parametrize("f", [0, -1])
def test_active_and_held(f):
    key, _ = m.v.find(m.GROUP)
    _, sec, gates, _, state = m.second.apparatus(key, f)
    y = m.response(key, f)
    assert np.linalg.norm(m.meter(key, f) - y["P"]) < TOL
    assert np.linalg.norm(y["D"] - np.outer([1, -1, 0], [1, -1, 0]) * RATE / 2) < TOL
    assert 0.048 < y["next"][2, 2].real < 0.051
    assert 0.049 < y["P"][2, 2].real < 0.055
    assert -0.0061 < y["P"][0, 1].imag < -0.0054
    sample = next(
        r
        for r in json.loads(member_price.m.OUT.read_bytes())["inputs"]["examples"]
        if r["group"] == m.GROUP
    )
    intact = member_price.m.guide(sample, f)
    ref = costs(intact, intact.launch())
    for a in (
        np.eye(3)[2],
        np.array([1, 1j, 0]) / np.sqrt(2),
        np.array([1, -1j, 0]) / np.sqrt(2),
    ):
        z = costs(sec, state[:, 1:] @ a) - ref
        np.testing.assert_allclose(
            z, [a.conj() @ y[t] @ a for t in ("D", "next")], rtol=0, atol=TOL
        )
    # Time reversal through the first quiet turn determines the held quadratures.
    u, d = m.sweep(sec, gates)
    full, _ = m.steady(u, d)
    a0 = gates[0]

    def reverse(z):
        return a0.conj().T @ z.conj() @ a0

    b = sec._generator(sec.layers[1])
    reverse_d = d + (b - u.conj().T @ b @ u) / 2
    for z, expected in ((u, u.conj().T), (d, reverse_d), (full, full)):
        assert np.linalg.norm(reverse(z) - expected) < TOL
    # Recover P on every coherent launch from the three diagonals only.
    p = y["P"]
    diag = np.diag(p).real
    h = (diag[0] - diag[1]) / 2
    for sign, index in ((1, 1), (-1, 0)):
        a = np.array([1, sign * 1j, 0]) / np.sqrt(2)
        assert abs(a.conj() @ p @ a - diag[index]) < TOL
        assert abs(a.conj() @ y["next"] @ a - y["next"][index, index]) > 0.005
    result = np.diag(diag).astype(complex)
    for j in range(3):
        k = (j + 1) % 3
        result[j, k] = (diag[(j + 2) % 3] - diag[j] - diag[k]) / 2 + 1j * h
        result[k, j] = result[j, k].conjugate()
    np.testing.assert_allclose(result, p, atol=TOL, rtol=0)
    assert np.max(abs(result @ np.ones(3))) < TOL


@pytest.mark.parametrize("f", [0, -1])
def test_derivative_and_independent_delay(f):
    key, _ = m.v.find(m.GROUP)
    _, sec, gates, _, state = m.second.apparatus(key, f)
    u, d = m.sweep(sec, gates)

    def turn(duration):
        v = np.eye(len(d))
        for lay in sec.layers:
            v = expm(-1j * duration * sec._generator(lay)) @ v
        return v

    step = 1.0e-5
    delta = 1j * u.conj().T @ (turn(1 + step) - turn(1 - step)) / (4 * step)
    assert np.linalg.norm(d - delta) < 1.0e-7
    # Independent eigenbasis and closed geometric sum for the same delays.
    phase, basis = np.linalg.eig(u)
    assert np.linalg.norm(basis.conj().T @ basis - np.eye(len(d))) < TOL
    h = basis.conj().T @ d @ basis
    p = (basis * np.diag(h)) @ basis.conj().T
    assert np.linalg.norm(m.meter(key, f) - m.contrast(p, state)) < TOL
    n = 2**m.BITS
    z = phase.conj()[:, None] * phase[None, :]
    mask = ~np.eye(len(d), dtype=bool)
    z[mask] = (1 - z[mask] ** n) / (n * (1 - z[mask]))
    z[~mask] = 1
    delayed = basis @ (h * z**m.DRAWS) @ basis.conj().T
    assert np.linalg.norm(delayed - m.finite(u, d)) < TOL
    assert np.linalg.norm(delayed - p) < m.PAD / 2
