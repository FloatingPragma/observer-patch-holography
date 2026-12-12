"""Native order phases, independent field evolution and displacement checks."""

import json

import numpy as np
import pytest

pytest.importorskip(
    "science.gateway_clock.gateway", reason="Requires the Collider checkout"
)
pytestmark = pytest.mark.collider

from model.candidate_laws.reciprocal_seam.openwave.row_27.phase_source.stationary.radiation.optical_mass.gateway.active.flower import (  # noqa: E402
    response as r,
    word as w,
)


def test_local_routing_and_cost():
    for name, stream in w.SOURCES.items():
        assert sum(a * a for a in w.P.boundary(stream).values()) == 24
        for j in range(3):
            for parity in (0, 1):
                assert w.run(j, name, parity)["lap"] == 44
    _, dr = r.m.exits(1.02, -1, -1)
    _, db = r.m.exits(1.02, -1, 1)
    np.testing.assert_allclose(
        np.vdot(dr, dr) - np.vdot(db, db), r.S, atol=1e-14, rtol=0
    )


def test_relative_word():
    # Both branch phases may be nonzero and the bare bridge phase is arbitrary.
    d, z, basis = w.native.optics()
    link = 0.17
    x = np.kron(np.array([[0, np.exp(4j * link)], [np.exp(-4j * link), 0]]), np.eye(3))

    def turn(t):
        return np.eye(6) + np.expm1(-1j * t) * (np.eye(6) - x) / 2

    prep = d @ turn(np.pi / 2)
    start = np.vstack([basis, np.zeros_like(basis)])
    common = 3 * np.pi / 2
    for a, b in [(0.89, -0.53), (-0.02, 0.0), (0.7, 0.7)]:
        word = np.diag(np.exp(-1j * np.repeat([a, b], 3)))
        full = (
            prep.conj().T
            @ word.conj().T
            @ turn(common)
            @ z
            @ turn(r.H)
            @ z
            @ word
            @ prep
            @ start
        )
        got = np.stack(
            [basis.conj().T @ full[:3], np.exp(4j * link) * basis.conj().T @ full[3:]]
        )
        for j, s in enumerate([1, -1]):
            y, _ = r.m.exits(a - b, -1, s)
            np.testing.assert_allclose(
                got[:, j, j], np.exp(-0.5j * (common + r.H)) * y, atol=2e-14, rtol=0
            )
            np.testing.assert_allclose(got[:, j, 1 - j], 0, atol=2e-14)


def grid(side):
    i, j = np.mgrid[:side, :side] * np.pi / side
    return 4 * (np.sin(i) ** 2 + np.sin(j) ** 2 + np.sin(i - j) ** 2)


def test_tape():
    points = np.array([[0, 0], [2, 1], [-4, 5], [8, 0], [9, 8]])
    lam = grid(96)
    omega = 2 * np.arcsin(np.sqrt(lam) / 6)
    denom = np.sin(omega)
    denom[0, 0] = 1
    for name, source in w.SOURCES.items():
        joint = (8 - lam) * (8 - lam if name == "both" else 2)
        got = r.tape(points, source, 23)
        for n in [1, 8, 23]:
            check = np.fft.ifft2(-r.H * lam * joint * np.sin(n * omega) / denom)
            np.testing.assert_allclose(
                got[n], check[tuple(points.T)], atol=2e-13, rtol=0
            )
    lam = grid(256)
    v = np.exp(-np.mean(np.sqrt(lam / (1 - lam / 36)) * (8 - lam) ** 2) / 72)
    np.testing.assert_allclose(r.visibility(), v, rtol=2e-7)


def test_marker():
    s, p, q = r.observer()
    xy = s @ r.m.a.gate.BASIS
    np.testing.assert_allclose(q.T @ xy, np.eye(2) * 1.432389791088094, atol=1e-14)
    np.testing.assert_allclose(np.exp(4j * np.pi / 3 * xy[:, 0]) @ q, 0, atol=1e-14)
    g = r.tape(s + [16, 0], r.FLOWER, 91)[91]
    signal = 1 - np.cos(g * r.Z)
    expected = r.H * signal @ q
    np.testing.assert_allclose(r.m.a.gate.incoming(s, p, signal), expected, atol=1e-15)
    moved = r.m.a.gate.drift(s, p, (-r.S / r.C + 1j) * signal)[1]
    np.testing.assert_allclose(moved, expected, atol=1e-14)


def test_comparison():
    original = json.loads((r.HERE / "readings.json").read_text())
    current = r.read()
    r.check(current, original)
    assert 3.49 < current["shape_ratio"] < 3.50
    for name, case in current["cases"].items():
        assert case["axis_motion"] < case["diagonal_motion"] < 0
        for key, fun in [("axis_power", r.axis), ("diagonal_power", r.diagonal)]:
            np.testing.assert_allclose(case[key], fun(48)[name], rtol=1e-12)
        for row in case["records"]:
            assert row["min_tail"] > 0
            assert row["quadrature_shift"] < 5e-9
            assert row["all_age"] + row["cosine_bound"] < 0
            if row["radius"] > 62:
                assert abs(row["relative"] - 1) < 0.01
