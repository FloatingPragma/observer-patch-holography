"""Open all three source contacts. Use the same isolated calibration for every range."""

import argparse
import json
from pathlib import Path

import numpy as np

from model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.retarded.release import (
    mesh,
)
from model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.retarded.source import (
    source,
)

HERE = Path(__file__).resolve().parent
SITES = np.array([source.chain(e, side) for e in range(6) for side in (-1, 1)])
Q = np.ones((4, 4)) - 4 * np.eye(4)
V = mesh.V @ mesh.B / 3
ONE = V - np.roll(V, 1, axis=0)
TWO = np.roll(V, -1, axis=0) - np.roll(V, 1, axis=0)


def dual(p, q):
    """Orient one edge in canonical order around an adjacent hexagon."""
    for j in range(6):
        for i, k in ((p, q), (q, p)):
            off = i - mesh.V[j - 1]
            if np.all(off % 3 == 0) and np.array_equal(k, mesh.V[j] + off):
                return j, off // 3, (1 if np.array_equal(p, i) else -1)
    raise ValueError("Not adjacent")


def calibration(E, F):
    """Two local parity settings after one isolated field advance."""
    vals = []
    for sites in SITES:
        g = np.array([[mesh.potential(E, x, y) for y in sites] for x in sites])
        vals.append(np.diag(Q @ g @ Q.T) / 108)
    v = np.array(vals)
    gaps = v[:, [0, 3]] - v[:, [1, 2]]
    omega = float(gaps.mean())
    np.testing.assert_allclose(gaps, omega, atol=1e-13, rtol=0)
    np.testing.assert_allclose(v[:, 1], v[:, 2], atol=1e-13, rtol=0)
    odd = (1 - F * np.cos(np.array([0, np.pi / 2]) - omega)) / 4
    x, y = 1 - 4 * odd
    return v, odd, np.arctan2(y, x)


def cross(E, positions):
    """Cross phases for every lower location on the source and on the probe."""
    spectators = mesh.V[::2] + 9 * mesh.U[::2]
    charges = np.column_stack((-3 * np.eye(6), np.ones((6, 3))))
    coords = np.vstack((mesh.V, spectators))

    def block(a, b):
        g = np.array([[mesh.potential(E, x, y) for y in b] for x in a])
        return Q @ g @ charges.T / 54

    return np.array([[block(a, coords + 3 * r) for a in SITES] for r in positions])


def response(D, Y, phases, T, base, edge, one, k, settings):
    """Derivative of hop visibility per unit opening work, for one driven seam."""
    step = ONE if one else TWO
    left = np.roll(phases, 1, axis=-1)
    right = phases if one else np.roll(phases, -1, axis=-1)
    source = (left + right) / 2
    probe = (left - right) / 2
    b = T * (probe[:, :, edge, :] + probe[:, :, edge + 1, :]) + (k @ step.T)[:, None, :]
    alpha = source[:, :, edge, :] - source[:, :, edge + 1, :]
    indices, dirs, orientation, delta = settings[edge]
    s = T - np.arange(T + 1)
    weight = mesh.window(s * mesh.C / (2 * base))

    def select(array):
        x = array[: T + 1, indices, dirs, :]
        return x if one else x + np.roll(x, -1, axis=-1)

    x, y = 12 * select(D), 12 * select(Y)
    even = np.sinh(x) * np.sin(y)
    odd = np.cosh(x) * np.sin(y)
    result = []
    for shift in (delta, np.zeros_like(delta)):
        rate = (alpha + shift[None, :, None]) * orientation[None, :, None]
        angle = rate[None] * s[:, None, None, None]
        z = np.einsum("t,trij->rij", weight, even * np.cos(angle)) - 1j * np.einsum(
            "t,trij->rij", weight, odd * np.sin(angle)
        )
        result.append(-2 * np.mean(z * np.exp(1j * b), axis=1))
    # Diagnostic only, omit the mixed sine term after phase correction.
    result.append(-2 * np.mean(z.real * np.exp(1j * b), axis=1))
    return np.array(result)


def prepare(positions, v, omega):
    offsets = np.vstack((mesh.ORIGIN, mesh.U))
    centres = (positions[:, None, :] - offsets[None, :, :]).reshape(-1, 2)
    settings = []
    for e in range(3):
        p = [dual(a[e], a[e + 1]) for a in SITES]
        direction, shift, signs = map(np.array, zip(*p))
        index = np.array(
            [np.flatnonzero(np.all(offsets == z, axis=1))[0] for z in shift]
        )
        indices = 7 * np.arange(len(positions))[:, None] + index
        delta = v[:, e] - v[:, e + 1]
        np.testing.assert_allclose(delta, omega * (1 - e), atol=1e-13, rtol=0)
        settings.append(
            (indices, direction, signs, (1 - e) * np.full(len(signs), omega))
        )
    return centres, settings


def solve(m, v):
    return np.linalg.solve(m, v[..., None])[..., 0]


def evaluate(T, base, positions, F1, F2, D, Y, phases, settings):
    # The unperturbed probe sees the same sharp probabilities in all banks.
    def parked(offset):
        a = np.roll(phases, 1, axis=-1) - np.roll(phases, -offset, axis=-1)
        return np.exp(1j * T * a).mean(axis=(1, 2))

    P = parked(0) * F1 ** (9 / 16)
    k = np.zeros_like(positions, dtype=float)
    for _ in range(4):
        z = P * np.exp(1j * k @ ONE.T)
        v = z.imag @ ONE / 6
        M = np.einsum("ri,ij,ik->rjk", z.real, ONE, ONE) / 6
        k -= solve(M, v)
    assert abs(v).max() < 1e-15
    zero = parked(1) * F2 * np.exp(1j * k @ TWO.T)
    results = []
    for edge in range(3):
        one = F1 ** (9 / 16) * response(D, Y, phases, T, base, edge, True, k, settings)
        two = F2 * response(D, Y, phases, T, base, edge, False, k, settings)
        correction = -solve(M, one.imag @ ONE / 6)
        adjusted = two.real - zero.imag * (correction @ TWO.T)
        results.append(adjusted @ V / 12)
    result = np.array(results)
    # Equal measured gap F1/16 in both cases. The outer changes each contribute F1/32.
    points = positions @ mesh.B
    radius = np.linalg.norm(points, axis=1)
    K = F2 * 144 * np.pi * mesh.K**2 / (128 * mesh.C)
    inward = -np.einsum("...ri,ri->...r", result, points) / radius
    outer = (inward[0] + inward[2]) / 2
    ratio = np.stack([inward[1, 0], outer[0], outer[1], outer[2]]) * radius**2 / K
    np.testing.assert_array_equal(inward[1, 0], inward[1, 1])
    return dict(
        steps=T,
        smallest_probe_recoil=np.linalg.eigvalsh(M).min(),
        inward_per_work=dict(
            central=inward[1, 0].tolist(),
            outer_bare=outer[0].tolist(),
            outer_corrected=outer[1].tolist(),
        ),
        ratios=ratio.tolist(),
    )


def survey(n, base):
    E, _, _, G = mesh.grids(n)
    F = np.exp(-8 * (2 * G[0, 0] - 2 * G[1, 0]))
    v, odd, omega = calibration(E, F)
    positions = np.array([[base, 0], [2 * base, 0], [base, base]])
    phases = cross(E, positions)
    centres, settings = prepare(positions, v, omega)
    times = [int(np.ceil(a * base / mesh.C)) for a in (4.25, 5)]
    if base == 32:
        times.append(442)
    F1, F2, (D, Y) = mesh.propagate(G, centres, max(times), single=True)
    runs = [evaluate(T, base, positions, F1, F2, D, Y, phases, settings) for T in times]
    return dict(
        period=n,
        base=base,
        positions=positions.tolist(),
        F1=F1,
        F2=F2,
        odd=odd.tolist(),
        omega=omega,
        work_gap=F1 / 16,
        runs=runs,
    )


def check(x, y):
    if isinstance(x, dict):
        assert x.keys() == y.keys()
        for key in x:
            check(x[key], y[key])
    elif isinstance(x, list):
        for a, b in zip(x, y, strict=True):
            check(a, b)
    elif isinstance(x, (float, np.floating)):
        np.testing.assert_allclose(x, y, atol=2e-14, rtol=3e-6)
    else:
        assert x == y


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    record = [survey(1024, 32), survey(1408, 48)]
    if args.verify:
        check(record, json.loads((HERE / "results.json").read_text()))
    else:
        print(json.dumps(record, indent=2))
