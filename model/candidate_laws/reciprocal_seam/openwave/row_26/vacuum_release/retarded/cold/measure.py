"""Two independent predictions for a broad stopped tag in release units."""

from pathlib import Path
import argparse
import json
import numpy as np
from model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.retarded.release.mesh import (
    B,
    C,
    K,
    U,
    V,
    potential,
    propagate,
    window,
    grids,
)
from model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.retarded.clock_pair.measure import (
    check,
    opening,
)

HERE = Path(__file__).resolve().parent
WIDTHS = np.array([1.0, 2.25, 5.25])
RANGES = (42, 55)
AXES = U[:3] @ B
CORNER = V @ B / 3
D1 = CORNER - np.roll(CORNER, 1, axis=0)
D2 = np.roll(CORNER, -1, axis=0) - np.roll(CORNER, 1, axis=0)


def prepare():
    grid = np.mgrid[-8:9, -8:9].reshape(2, -1).T
    vertices = 3 * grid[:, None, :] + V
    r2 = np.einsum("...i,...i->...", vertices @ B, vertices @ B) / 9
    occ = np.maximum(1 - r2[None, :, :] / WIDTHS[:, None, None] ** 2, 0) ** 3
    sizes = (occ > 0).sum((1, 2)) // 3
    psi = occ / np.sqrt((occ**2).sum((1, 2)) / 3)[:, None, None]
    w1 = psi * np.roll(psi, 1, axis=2) / 2
    w2 = np.roll(psi, 1, axis=2) * np.roll(psi, -1, axis=2)
    active = np.any(w1 + w2 > 0, axis=(0, 2))
    return grid[active], sizes, w1[:, active], w2[:, active]


def fields(E, grid, radius, charge):
    # The order prices of the full charge words include the fixed companions.
    fixed = np.array([V[i] + 24 * U[i] for i in (0, 2, 4)])
    companions = [1, 1, 1] if charge == -3 else [-3, 1, 1]
    coords = 3 * grid[:, None, :] + V
    points, indices = np.unique(
        np.vstack([coords.reshape(-1, 2), fixed]), axis=0, return_inverse=True
    )
    look = indices[:-3].reshape(coords.shape[:2])
    result = []
    for side in (1, -2):
        component = []
        for a in range(6):
            source, amount = opening(a, side)
            price = (
                amount
                @ np.array(
                    [
                        [potential(E, x, y + 3 * radius * U[0]) for y in points]
                        for x in source
                    ]
                )
                / 54
            )
            value = (
                charge * price[:, look]
                + (price[:, indices[-3:]] @ companions)[:, None, None]
            )
            component.append(value)
        result.append(np.array(component))
    return np.array(result).transpose(0, 2, 3, 1, 4)


def read(E, grid, dist, charge, F4, D, Y, horizon, one):
    s = horizon - np.arange(horizon + 1)[:, None, None, None]
    w = window(s * C / 64)
    F = F4 ** (charge**2 * (1 if one else 3) / 16)
    x = -4 * charge * D[: horizon + 1]
    y = -4 * charge * Y[: horizon + 1]
    common = -F * 2 * w * np.sin(y)
    even, odd = common * np.sinh(x), common * np.cosh(x)
    blank = 0j
    driven = 0j
    for m, h in fields(E, grid, dist, charge):
        after = m if one else np.roll(m, -1, axis=2)
        v = (np.roll(m, 1, axis=2) - after) / 2
        after = h if one else np.roll(h, -1, axis=2)
        u = (np.roll(h, 1, axis=2) + after) / 2
        j = (np.roll(h, 1, axis=2) - after) / 2
        phase = np.exp(2j * horizon * v)
        blank += F * (phase * np.cos(2 * horizon * j)).mean(axis=1) / 2
        accum = np.einsum("trij,trij->rij", even, np.cos(2 * s * u)) - 1j * np.einsum(
            "trij,trij->rij", odd, np.sin(2 * s * u)
        )
        driven += (accum * phase).mean(axis=1) / 2
    return np.array([blank, driven])


def stop(c, w):
    k = np.zeros((len(w), 2))

    def costs(phase):
        return 1.5 - np.sum(w * phase.real, (1, 2))

    for _ in range(5):
        phase = np.exp(1j * (k @ D1.T))[:, None, :]
        a, b = c[:, None] * phase
        velocity = np.einsum("wfe,wfe,ei->wi", w, a.imag, D1)
        B0 = np.einsum("wfe,wfe,ei,ej->wij", w, a.real, D1, D1)
        if np.max(abs(velocity)) < 1e-15:
            break
        k -= np.linalg.solve(B0, velocity[..., None])[..., 0]
    assert np.max(abs(velocity)) < 1e-14
    assert np.min(np.linalg.eigvalsh(B0)) > 0
    change = np.einsum("wfe,wfe,ei->wi", w, b.imag, D1)
    dk = -np.linalg.solve(B0, change[..., None])[..., 0]
    slope = -np.sum(w * b.real, (1, 2))
    scans = []
    for axis in AXES:
        scans.append(
            np.array(
                [
                    costs(a * np.exp(1j * theta * D1 @ axis))
                    for theta in (0, np.pi, -np.pi, 2 * np.pi)
                ]
            )
        )
    scans = np.array(scans).transpose(2, 0, 1)
    np.testing.assert_allclose(
        (scans[:, :, 1] - scans[:, :, 2]) / 4, velocity @ AXES.T, atol=2e-15
    )
    np.testing.assert_allclose(
        (scans[:, :, 3] - scans[:, :, 0]) / 8,
        np.einsum("ai,wij,aj->wa", AXES, B0, AXES),
        atol=2e-15,
    )
    return k, dk, scans, B0, slope


def moments(grid, w1, w2):
    S = w2.sum(axis=(1, 2))
    offset = np.einsum("nfe,fi,ei->n", w2, grid @ B, CORNER)
    return w1.sum(axis=(1, 2)), S - 6 * offset


def data():
    grid, sizes, w1, w2 = prepare()
    A, L = moments(grid, w1, w2)
    E, _, G2, G = grids(1024)
    allrows = []
    for R in RANGES:
        positions = np.unique(
            np.vstack([grid + (R + i) * U[0] for i in (-1, 0, 1)]), axis=0
        )
        ids = {tuple(p): i for i, p in enumerate(positions)}
        for medium, mesh in enumerate((G2, G)):
            F, _, raw = propagate(mesh, positions, 392, single=True)
            for q in (-3, 1):
                F1 = F ** (q * q / 16)
                F2 = F1**3
                J = 16 * q * q * np.pi * K**2 / (8 * C * R)
                for T in (334, 392):
                    prices = []
                    for r in (R - 1, R, R + 1):
                        at = [ids[tuple(p)] for p in grid + r * U[0]]
                        D, Y = raw[:, : T + 1][:, :, at]
                        work = read(E, grid, r, q, F, D, Y, T, True)
                        rec = stop(work, w1)
                        prices.append(rec[-1])
                        if R != r:
                            continue
                        k, dk, scans, mob, _ = rec
                        pair = read(
                            E,
                            grid,
                            r,
                            q,
                            F,
                            D + np.roll(D, -1, axis=3),
                            Y + np.roll(Y, -1, axis=3),
                            T,
                            False,
                        )
                        phase = np.exp(1j * k @ D2.T)[:, None, :]
                        vis = (pair[1] + 1j * (dk @ D2.T)[:, None, :] * pair[0]) * phase
                        motion = (w2 * vis.real).sum(axis=1) @ CORNER / 2
                    rise, _, fall = prices
                    predicted = F2 * J * L / (16 * R)
                    slope = mob[:, 0, 0] * (rise - fall) / 2
                    frozen = F1**2 * A**2 * J / (6 * R)
                    for i, width in enumerate(WIDTHS):
                        allrows.append(
                            dict(
                                R=R,
                                charge=q,
                                width=width,
                                owners=int(sizes[i]),
                                T=T,
                                mesh=medium,
                                kick=k[i].tolist(),
                                dk=dk[i].tolist(),
                                bins=scans[i].tolist(),
                                mobility=mob[i].tolist(),
                                work_slopes=[float(p[i]) for p in prices],
                                motion=motion[i].tolist(),
                                inward=-motion[i, 0],
                                prediction=predicted[i],
                                outward_from_prices=slope[i],
                                price_prediction=frozen[i],
                                motion_ratio=-motion[i, 0] / predicted[i],
                                price_ratio=slope[i] / frozen[i],
                            )
                        )
            del raw
    return dict(weights=A.tolist(), response=L.tolist(), gap=F, rows=allrows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    result = data()
    if args.verify:
        check(result, json.loads((HERE / "readings.json").read_text()))
        print(
            "Verified the cold release, stopping kicks and three-station work gradient."
        )
    else:
        print(json.dumps(result, indent=2))
