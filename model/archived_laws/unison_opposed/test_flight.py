"""Check both the field and the inference of sectors from the instruments."""

import numpy as np
import pytest
from scipy.linalg import polar
from ..unison import observer
from ..unison_loom.circuit_work.release import compare as compare_release
from . import flight, sectors, stationarity


def reports(hand, arm):
    args = hand, 1, 63192, arm
    first = flight.trial(*args)
    other = flight.trial(*args, reverse=True)
    compare_release(first, other, hands=True)
    results = []
    for sample, receiver in ((first, 0), (other, 79)):
        info, tape = observer.delivered(*sample, who=receiver, corner_bundle=True)[:2]
        results.append(sectors.read(info, tape, hand, arm)[0])
    assert results[0] == results[1]
    return results[0], info, tape


@pytest.mark.parametrize("arm", ["plus", "minus", "phase"])
def test_sector_sign_and_negatives(arm):
    key = arm + "-single"
    a, info, tape = reports("spindle", key)
    assert a["steps"] == 35 and a["forecasts"] == 16800
    assert a["stationarity"]["uncertain"] == a["stationarity"]["tied"] == 0
    assert a["range"]["late"][0] > 0
    for sign in ("plus", "minus"):
        result = a["blind"][sign]
        if sign == arm:
            assert not result["all"]
        else:
            assert result["origin"] > 0 and result["sites"] == 76
    if arm == "phase":
        assert a["incompatible"] > 0 and a["determinants"] > 0
        return
    assert a["incompatible"] == a["determinants"] == 0
    for column, reason in [
        (-39, "signed propagation"),
        (-18, "phase common"),
        (-1, "exchange"),
        (-21, "rank"),
    ]:
        lab = tape["lab"].copy()
        lab[-1, 0, column] += 100000
        with pytest.raises(ArithmeticError, match=reason):
            sectors.read(info, dict(tape, lab=lab), "spindle", key)


def test_no_turn_tie_and_partial_survey():
    a, _, _ = reports("loom", "phase-opening")
    assert a["blind"]["plus"]["all"] == a["blind"]["minus"]["all"] == 0
    assert a["incompatible"] and "uncertain" not in a["stationarity"]
    data = flight.trial("spindle", 0, 60191, "plus-single")
    reading = observer.delivered(*data, who=0, corner_bundle=True)
    assert set(sectors.read(*reading[:2], "spindle", "plus-single")[0]) == {"rows"}


def test_constant_links_allow_a_rigid_wave():
    # A common port reading turns by exp(-i theta) on every contact.
    d = stationarity.certificates(np.ones((10, 4, 3), complex), 0.5)
    assert d["separated"] == 0 and d["uncertain"] == 12 and d["tied"] == 66
    # A constant angular advance must stay eligible too.
    z = np.exp(0.1j * np.arange(10)[:, None, None] * np.arange(12).reshape(4, 3))
    assert stationarity.certificates(z, 0.5)["uncertain"] == 12


def test_separated_transports_force_only_the_two_channel_projections():
    # With three ports per vertex use the simple tetrahedral
    # contact graph. This is a linear algebra control, not a law release.
    rng = np.random.default_rng(8149)
    h = np.array([[j for j in range(4) if j != i] for i in range(4)])
    rev = np.array([[list(h[j]).index(i) for j in row] for i, row in enumerate(h)])
    partner = (3 * h + rev).ravel()
    phases = np.exp(1j * rng.normal(size=(6, len(partner))))
    phases = phases * phases[:, partner].conj()
    d = stationarity.certificates(phases.reshape(6, 4, 3), 0.5)
    assert d["tied"] == d["uncertain"] == 0
    C = np.kron(np.eye(4), 2 * np.ones((3, 3)) / 3 - np.eye(3))
    I = np.eye(12)
    S = phases[:, :, None] * I[partner]
    for b in (0.0, 0.5):
        n = np.sqrt(1 - b * b)
        plus, minus = (C @ (n * S - 1j * sign * b * I) for sign in (1, -1))
        for right, expected in ((plus, 1), (minus, int(b == 0))):
            equations = np.vstack(
                [
                    np.kron(a, I) - np.kron(I, r.T)
                    for a, r in zip(plus, right, strict=True)
                ]
            )
            assert 144 - np.linalg.matrix_rank(equations, tol=1.0e-8) == expected


X = np.array([[0, 1], [1, 0]], complex)
Y = np.array([[0, -1j], [1j, 0]], complex)
Z = np.diag([1.0, -1.0])
axes = np.stack([X, Y, Z])


def adj(m):
    return m.T.conj()


def root(axis):
    v, B = np.linalg.eigh(np.einsum("i,ijk->jk", axis, axes))
    return B[:, 1]


def compare(M, angle, rng):
    # M has two rows in the half-turned frame.
    n, b = np.cos(angle), np.sin(angle)
    N = np.linalg.norm(M) ** 2
    M = M / np.sqrt(N)
    rho = M @ adj(M)
    r = np.einsum("ij,kji->k", rho, axes).real

    def length(A):
        a, b = abs(A) ** 2
        return float(np.sqrt(np.maximum(0, (a + b) ** 2 - n * n * (a - b) ** 2)).sum())

    D = abs(np.linalg.det(M))
    lo = np.sqrt(b * b + n * n * (r[0] ** 2 + r[1] ** 2))
    hi = np.sqrt(max(0, 1 - n * n * r[2] ** 2))
    sectors.require(abs(hi * hi - lo * lo - 4 * n * n * D * D) < 1e-10, "defect")
    # Construct two pure vectors with equal projection onto the
    # transverse plane, or with the same vertical coordinate.
    for i, goal in ((2, lo), (0, hi)):
        w = np.sqrt(max(0.0, 1 - np.delete(r, i) @ np.delete(r, i)))
        if w < 1.0e-6:
            sectors.require(abs(length(M) - goal) < 2e-6, "boundary")
            continue
        p = np.clip((1 + r[i] / w) / 2, 0.0, 1.0)
        s = r.copy()
        s[i] = w
        a = root(s) * np.sqrt(p)
        s[i] = -w
        d = root(s) * np.sqrt(1 - p)
        T = np.column_stack([a, d])
        sectors.require(np.max(abs(T @ adj(T) - rho)) < 1e-9, "resolution")
        if D > 1.0e-5:
            U = np.linalg.solve(M, T)
            sectors.require(np.max(abs(U @ adj(U) - np.eye(2))) < 1e-7, "basis")
        sectors.require(abs(length(T) - goal) < 2e-7, "attain")
    # Check extrema on independent arbitrary resolutions.
    for _ in range(10):
        W, _ = np.linalg.qr(rng.normal(size=(2, 2)) + 1j * rng.normal(size=(2, 2)))
        q = length(M @ W)
        sectors.require(lo - 1.0e-7 <= q <= hi + 1.0e-7, "range")
    half = np.cos(angle / 2) * np.eye(2) - 1j * np.sin(angle / 2) * X
    u, v = adj(half) @ M
    x, y = half @ M
    f = np.stack([u, x])
    g = np.stack([y, v])
    U, _ = polar(f @ adj(g))
    sectors.require(abs(np.vdot(f, U @ g).real - lo) < 1.0e-8, "interferometer")
    sectors.require(abs(np.linalg.norm(f) * np.linalg.norm(g) - hi) < 1.0e-8, "full")


def test_bounds():
    rng = np.random.default_rng(591378)
    draws = [rng.normal(size=(2, 2)) + 1j * rng.normal(size=(2, 2)) for _ in range(8)]
    for t in (0.0, 0.1, np.pi / 6, 0.84, 1.51):
        for m in [
            *draws,
            np.eye(2),
            np.ones((2, 2)),
            np.diag([1.0, 0.0]),
            np.diag([0.0, 1.0]),
        ]:
            compare(m, t, rng)
