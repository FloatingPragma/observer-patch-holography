"""Two consecutive comparisons of fluctuation rates from the same field."""

from pathlib import Path
import argparse
import json

import numpy as np

from model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.retarded.cold.dual.survey import (
    CHARGE,
    mesh,
    ruler,
    unit_means,
)

HERE = Path(__file__).resolve().parent
RADII = ruler.RADII
TURNS = (334, 392)


def rates(fractions):
    # Each column compares the same two opposite edge directions.
    radial, oblique = fractions[:, 0], fractions[:, 1]
    return np.column_stack((radial, oblique, (radial + 2 * oblique) / 3))


def contrast(a):
    return (a[-1] - a[0]) / (1 / RADII[0] - 1 / RADII[-1])


def measure(e, grid):
    _, _, (d, y) = mesh.propagate(
        grid, RADII[:, None] * mesh.U[0], max(TURNS) + 2, single=True
    )
    t = np.arange(len(y))[:, None, None, None]
    y = y - t * unit_means(e) / 108
    g = mesh.propagate(grid, np.array([[0, 0]]), 2, single=True)[2][0, :, 0, 0, 0]
    variances = [g[0], 2 * (g[0] - g[1]), 6 * g[0] - 8 * g[1] + 2 * g[2]]
    answers = []
    H = CHARGE**2 * np.pi * mesh.K**2 / (2 * mesh.C * g[0])
    pole = (
        H
        / 2
        * np.array(
            [1 - 8 / (3 * np.pi), 1 / 4 + 1 / (3 * np.pi), 1 / 2 - 2 / (3 * np.pi)]
        )
    )
    for T in TURNS:
        w = mesh.window((T - np.arange(T + 1)) * mesh.C / 64)
        fractions = []
        for j, v in enumerate(variances):
            a, b = [np.diff(z[: T + j + 1], n=j, axis=0) for z in (d, y)]
            shift = np.einsum("n,nrab,nrab->rb", w, a, b) * 4 * CHARGE**2 / (6 * v)
            radial = shift[:, [0, 3]].mean(axis=1)
            oblique = shift[:, [1, 2, 4, 5]].mean(axis=1)
            fractions.append(rates(np.column_stack((radial, oblique))))
        first, second = np.diff(fractions, axis=0) / 2
        answers.append(
            dict(
                wait=T,
                variance=variances,
                change=np.array(fractions).tolist(),
                rate=first.tolist(),
                second=second.tolist(),
                prediction=pole.tolist(),
                mass_ratio=contrast(first).tolist(),
                second_ratio=contrast(second).tolist(),
            )
        )
    return answers


def data():
    e, _, coarse, fine = mesh.grids(1024)
    return dict(radii=RADII.tolist(), fine=measure(e, fine), coarse=measure(e, coarse))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--verify", action="store_true")
    result = data()
    if parser.parse_args().verify:
        ruler.check(result, json.loads((HERE / "readings.json").read_text()))
        print("Verified the radial and rotated rates at both waits.")
    else:
        print(json.dumps(result, indent=2, allow_nan=False))
