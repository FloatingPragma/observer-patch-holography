"""Covariance of paired face potentials from the magnetic survey."""

import argparse
import json
from pathlib import Path

import numpy as np

from model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.retarded.cold import (
    ruler,
)
from model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.retarded.release import (
    mesh,
)

HERE = Path(__file__).resolve().parent
DIR = mesh.U @ mesh.B
CHARGE = 4


def unit_means(E):
    """Longitudinal overlap on disjoint bonds, from the static face Green function."""
    z = np.vstack(([0, 0], mesh.U))
    p = (
        ruler.RADII[:, None, None, None] * mesh.U[0]
        + z[None, None, :, :]
        - z[None, :, None, :]
    )
    f = E[p[..., 0], p[..., 1]]
    return -(f[:, :1, :1] + f[:, 1:, 1:] - f[:, :1, 1:] - f[:, 1:, :1])


def survey(D, Y, T, F, blank):
    scale = -np.log(F)
    weights = mesh.window((T - np.arange(T + 1)) * mesh.C / 64)

    def compare(d, y, harmonic=0):
        # d,y include neither source charge nor receiver harmonic.
        if harmonic:
            a = harmonic * CHARGE
            values = np.sinh(a * d) * np.sin(a * y) / a**2
        else:
            values = d * y
        return np.einsum("n,nrab->rb", weights, values) * 2 * CHARGE**4 / (6 * scale)

    x, y = D[: T + 1], Y[: T + 1]
    single = compare(x, y)
    metric = single @ np.linalg.pinv(ruler.fit(DIR)).T
    H = CHARGE**4 * np.pi * mesh.K**2 / (4 * mesh.C * scale)
    factor = ruler.RADII[:, None] / H
    tests = []
    for lag, sign in ((1, 1), (1, -1), (2, -1)):

        def combine(a):
            return a + sign * np.roll(a, -lag, axis=-1)

        actual = compare(combine(x), combine(y))
        predicted = metric @ ruler.fit(combine(DIR.T).T).T
        opposite = (actual + np.roll(actual, 3, axis=-1)) / 2
        tests.append(
            dict(
                lag=lag,
                sign=sign,
                variance=2 + sign * 2 * blank[lag] / blank[0],
                squared_displacement=float(np.linalg.norm(combine(DIR.T).T[0]) ** 2),
                first=actual[0].tolist(),
                last=actual[-1].tolist(),
                error=np.max(abs((opposite - predicted) * factor)),
            )
        )
    controls = [np.max(abs((single - compare(x, y, m)) * factor)) for m in (1, 3)]
    return dict(
        wait=T,
        H=H,
        one=single.tolist(),
        metric=metric.tolist(),
        radii=ruler.RADII.tolist(),
        length=ruler.flux(ruler.RADII, metric),
        prediction=H * (1 - 8 / (3 * np.pi)) / 2,
        tests=tests,
        harmonic_errors=controls,
    )


def measure():
    E, _, coarse, fine = mesh.grids(1024)
    pos = ruler.RADII[:, None] * mesh.U[0]

    def run(grid):
        f, _, (D, Y) = mesh.propagate(grid, pos, 392, single=True)
        lag = np.arange(len(Y))[:, None, None, None]
        transverse = Y - lag * unit_means(E) / 108
        blank = mesh.propagate(grid, np.array([[0, 0]]), 1, single=True)[2][0, 0, 0, 0]
        np.testing.assert_allclose(
            blank[0], -2 * np.log(f) / CHARGE**2, atol=1e-15, rtol=0
        )
        assert not np.any(Y[:17])
        return [survey(D, transverse, T, f, blank) for T in (334, 392, 80, 16)]

    return dict(fine=run(fine), coarse=run(coarse))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    result = measure()
    if args.verify:
        ruler.check(result, json.loads((HERE / "survey.json").read_text()))
        print("Verified the magnetic survey at four horizons and both regulators.")
    else:
        print(json.dumps(result, indent=2, allow_nan=False))
