"""No refocusing. Identical four-word stations, continuous weak source."""

from itertools import product
from pathlib import Path
import argparse
import json
import numpy as np
from model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.retarded.clock_pair.measure import (
    COEFF,
    RADII,
    C,
    U,
    grids,
    potential,
    propagate,
    window,
    check,
)

HERE = Path(__file__).resolve().parent
NODES = np.array([[2, -1], [1, 1], [2, 2], [1, 4]])
EXTRA = np.array([[-4, 5], [-5, 4], [-4, -1], [-2, 4], [-1, 2], [-1, 8]])
POINTS = np.vstack([NODES, EXTRA, 3 - EXTRA])


def orders(a):
    # Blue on bond a, red faces it. Plus is lower first on the blue bond.
    mean = np.array([-3, 1, 1, -3] + [-3, 1, 1, 1, 1, 1] * 2)
    diff = np.zeros_like(mean)
    mean[2 * a : 2 * a + 2] = [-1, -1]
    diff[2 * a : 2 * a + 2] = [-2, 2]
    return np.array([mean, diff])


def prices(E):
    def block(r):
        return (
            np.array(
                [[potential(E, x, y + 3 * r * U[1]) for y in POINTS] for x in POINTS]
            )
            / 54
        )

    H = block(0)
    charges = np.array([p[0] + s * p[1] for p in map(orders, (0, 1)) for s in (-1, 1)])
    costs = np.diag(charges @ H @ charges.T) / 2
    np.testing.assert_allclose(costs, costs[0], atol=2e-13, rtol=0)
    X = np.array([block(r) for r in RADII])
    return costs, X


def run(X, F, D, Y, T, impulse=False):
    n = np.arange(len(D))[:, None]
    w = window((T - n) * C / 64)
    s, t = (0, n) if impulse else (T - n, T)
    front = np.zeros((2, len(RADII)))
    mixing = np.zeros_like(front)
    opening = np.zeros_like(front)
    for a, b in product(range(2), repeat=2):
        H = orders(a) @ X @ orders(b).T
        alpha = 2 * s * H[:, 1, 0]
        beta = 2 * t * H[:, 0, 1]
        j = 1 + b - a
        x, y = 16 * D[:, :, j], 16 * Y[:, :, j]
        # Source sign has half its contrast on each bond.
        z = -F * F * w * np.sin(y)
        front[b] += (z * np.sinh(x) * np.cos(alpha) * np.cos(beta)).sum(axis=0)
        mixing[b] += (z * np.cosh(x) * np.sin(alpha) * np.sin(beta)).sum(axis=0)
        opening[b] += F * np.cos(beta[0]) * np.cos(2 * T * H[:, 1, 1]) / 2
    total = front + mixing
    rows = []
    for i, r in enumerate(RADII):
        impulse_unit = COEFF * F * F / (4 * r * r)
        kick = total[0, i] - total[1, i]
        row = dict(
            R=int(r),
            near=total[0, i],
            far=total[1, i],
            shift=total[:, i].mean(),
            work_ratio=-total[:, i].mean() / (r * impulse_unit),
            acceleration=kick / 16,
            reversed=-kick / 16,
            prediction=-impulse_unit / 16,
            ratio=-kick / impulse_unit,
            front_ratio=(front[1, i] - front[0, i]) / impulse_unit,
            mixed_ratio=(mixing[1, i] - mixing[0, i]) / impulse_unit,
        )
        if not impulse:
            row["blank_gap"] = opening[:, i].mean()
        rows.append(row)
    return dict(wait=T, impulse=impulse, rows=rows)


def data():
    E, _, G2, G = grids(1024)
    positions = (RADII[:, None] + [-1, 0, 1]).reshape(-1, 1) * U[1]
    costs, X = prices(E)
    out = []
    for mesh in (G2, G):
        F, _, (D, Y) = propagate(mesh, positions, 392, single=True)
        args = (X, F, *(z[:, :, 0, 0].reshape(len(z), -1, 3) for z in (D, Y)))
        out.append(
            dict(
                gap=F,
                runs=[
                    run(*args, T, pulse) for pulse in (False, True) for T in (334, 392)
                ],
            )
        )
    return dict(costs=costs.tolist(), coarse=out[0], fine=out[1])


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--verify", action="store_true")
    result = data()
    if parser.parse_args().verify:
        check(result, json.loads((HERE / "readings.json").read_text()))
        print(
            "Verified both windows and both regulators without local phase correction."
        )
    else:
        print(json.dumps(result, indent=2))
