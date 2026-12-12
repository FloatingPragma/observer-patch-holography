"""Exterior light response for the matched source and the positive three-contact dimer."""

import argparse
import json
from pathlib import Path
import numpy as np

from model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.retarded.cold.source import (
    measure,
)
from .. import response as old
from . import pulses

HERE = Path(__file__).resolve().parent
g = old.g
AXES = g.U @ g.B
BEARINGS = AXES - np.roll(AXES, -1, axis=0)
P = 4
POSITIONS = np.array([[42, 0], [48, 0], [55, 0], [24, 24], [30, 30]])
OFFSETS = np.array([np.zeros_like(g.U), np.roll(g.U, -1, axis=0)])


def source():
    h, _, _, contacts, labels = measure.local()
    uniform = np.eye(3)[labels] / np.sqrt(30)
    _, modes = np.linalg.eigh(uniform.T @ h @ uniform)
    weights = (measure.S - 1) / (measure.S + 1)
    shift = (
        (uniform @ modes) * np.array([-weights, weights - 1, 1]) @ (uniform @ modes).T
    )
    np.testing.assert_allclose(np.diag(shift), 0, atol=1e-15)
    work = float((shift * h).sum())
    bonds = np.einsum("ij,aij->a", shift, contacts)
    np.testing.assert_allclose([work, bonds.sum()], measure.S - 1, atol=1e-14)
    sites = measure.band.k.inventory()[0][:16]
    words, _ = measure.price.component()
    charges = np.array([measure.price.charges(w)[:16] for w in words])
    table = np.array([charges[labels == i][0] for i in range(3)])
    np.testing.assert_equal(charges, table[labels])
    assert np.all(table.sum(axis=1) == 0)
    return (
        dict(work=work, bonds=bonds.tolist(), low_probability=weights),
        np.asarray(sites),
        table,
    )


def prices(E, sites, table, pos):
    """Two active bonds × six rotations × six receivers × two A × two B sectors."""
    orders = np.array([[-3, 1, 1, 1], [1, -3, 1, 1]])
    receivers = np.array([old.cell(i) for i in range(6)]) + 3 * pos

    def rotated(i):
        support = sites @ g.U[[i, (i + 1) % 6]]
        pair = np.array(
            [[g.potential(E, x, y) for y in receivers.reshape(-1, 2)] for x in support]
        )
        return (table @ pair).reshape(3, 6, 4) @ orders.T / 54

    all_sectors = np.array([rotated(i) for i in range(6)])
    active = np.stack([all_sectors[:, 1:3], all_sectors[:, 0:2]]).transpose(
        0, 1, 3, 2, 4
    )
    first = active[..., 0, :] - active[..., 1, :]
    second = active[..., 0] - active[..., 1]
    return (
        first.mean(axis=-1),
        second.mean(axis=-1),
        (first[..., 0] - first[..., 1]) / 2,
    )


def factor(H, T, cross, bonds, diff, same):
    """Trace the source insertion in a receiver history pair, including both orderings."""
    alpha, beta, j2 = cross
    lag = np.arange(T + 1)
    s = T - lag
    weights = g.window(s * g.C / (2 * g.BASE))
    z = P**2 * sum(k * H[j : j + T + 1] for j, k in enumerate(diff))
    assert np.max(abs(z.imag[:12])) == 0
    a = s[:, None, None, None] * (alpha + same * j2)
    b = beta * ((T + np.arange(len(diff))) @ diff)
    response = np.sin(z.imag) * (
        np.sinh(z.real) * np.cos(a) + 1j * np.cosh(z.real) * np.sin(a)
    )
    return (
        -2 * np.einsum("t,tajk,ajk,a->k", weights, response, np.exp(-1j * b), bonds) / 6
    )


def transfer(H, T, cross, bonds, G, cal):
    """One row of the phase-to-emission derivative on a uniform renewal schedule."""
    F = cal["visibility"]
    slot = np.array([F * factor(H, T - j, cross, bonds, [1], 0).real for j in range(3)])
    # The zero and first powers come from the first two events, the second
    # power restores P0 when P2-P1 is taken.
    active = slot.T * [1, -2, 1]
    inactive = np.zeros_like(active)
    angle = cal["aperture"]
    active[:, 2] -= np.cos(angle) * slot[2]
    for diff, same, w in pulses.pairs(G):
        if diff[2] == 0:
            continue
        f = factor(H, T - 2, cross, bonds, diff, same)
        weight = np.sin(angle) * np.imag(w * f)
        (inactive if same else active)[:] += weight[:, None] * diff[::-1]
    return active, inactive


def projection(transfer, normal, k):
    """Projected index at fixed wave vector from the full complex temporal kernel."""
    strength = 4 * np.sin(k * (BEARINGS @ normal) / 2) ** 2
    lam = strength.sum() / 2
    omega = 2 * np.arcsin(old.H * np.sqrt(lam) / 2)
    z = np.exp(1j * omega)
    num = transfer @ np.array([1, z, z**2])
    return (
        -old.H
        * P**2
        / (2 * old.KAPPA)
        * np.mean(num * strength)
        / (lam * 2 * omega * np.sin(omega))
    )


def forecast(D, b=48, s=6):
    R = np.hypot(s, b)
    return dict(
        impact=b,
        half_path=s,
        delay=2 * D * (3 * np.arcsinh(s / b) - 2 * s / R) / g.C,
        inward_normal=2 * D * (3 * s / (b * R) - 2 * s * b / R**3),
        inward_tangent=2 * D * (3 * s / (b * R) + 2 * s * b / R**3),
    )


def compare():
    settings, sites, table = source()
    E, _, _, G = g.grids(1024)
    points = (POSITIONS[:, None, None, :] - OFFSETS[None, :, :, :]).reshape(-1, 2)
    points = np.vstack([points, [0, 0]])
    F, _, (D, Y) = g.propagate(G, points, max(g.TIMES), single=True)
    auto = D[:3, -1, 0, 0] + 1j * np.array([0, 1 / 324, (2 / 3 - 2 / 9) / 108])
    cal = pulses.calibrate(auto)
    np.testing.assert_allclose([F, cal["visibility"]], measure.F, atol=1e-10)
    eta = P**4 * np.pi * g.K**2 / (4 * g.C) * settings["work"]
    coef = old.H * P**2 * cal["dephased_gain"] * eta / (32 * old.KAPPA * old.GAMMA)
    H = (D[:, :-1] + 1j * Y[:, :-1]).reshape(len(D), len(POSITIONS), 2, 6, 6, 6)
    H = np.diagonal(H, axis1=3, axis2=4).swapaxes(-1, -2)
    H = H - np.roll(H, -1, axis=-1)
    records = []
    for i, pos in enumerate(POSITIONS):
        cross = prices(E, sites, table, pos)
        R = np.linalg.norm(pos @ g.B)
        N = pos @ g.B / R
        for T in g.TIMES:
            active, diagonal = transfer(H[:, i], T, cross, settings["bonds"], auto, cal)
            tests = []
            for k in (0.1, 0.2, 0.3):
                for direction in (N, np.array([-N[1], N[0]])):
                    approx = coef * (1 + 2 * (N @ direction) ** 2) / R
                    a, b = [projection(x, direction, k) for x in (active, diagonal)]
                    odd = b - a
                    transparent = b + cal["bias"] * a
                    tests.append(
                        dict(
                            wave_number=k,
                            direction=direction.tolist(),
                            shift=transparent.real,
                            imaginary=transparent.imag,
                            odd=odd.real,
                            even=(b + a).real,
                            dephased=b.real,
                            leading=approx,
                            ratio=transparent.real / approx,
                        )
                    )
            records.append(
                dict(
                    time=T,
                    pos=pos.tolist(),
                    active=active.tolist(),
                    diagonal=diagonal.tolist(),
                    tests=tests,
                )
            )
    return dict(
        source=settings,
        autocorrelation=np.c_[auto.real, auto.imag].tolist(),
        calibration=cal,
        eta=eta,
        coefficient=coef,
        forecast=forecast(coef),
        records=records,
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    parser = argparse.ArgumentParser()
    parser.add_argument("--verify", action="store_true")
    result = compare()
    if parser.parse_args().verify:
        g.verify(result, json.loads((HERE / "readings.json").read_text()))
        print("Verified source work, aperture, history sums and exterior index.")
    else:
        print(json.dumps(result, indent=2, allow_nan=False))
