"""One-hop log visibility tensor. Two-step and charge tests kept separate."""

from pathlib import Path
import argparse
import json

import numpy as np

from model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.retarded.cold.measure import (
    C,
    K,
    D1,
    D2,
    grids,
    propagate,
    check,
    read,
)

HERE = Path(__file__).resolve().parent
RADII = np.arange(42, 56)


def fit(d):
    return np.column_stack([d[:, 0] ** 2, 2 * d[:, 0] * d[:, 1], d[:, 1] ** 2])


def infer(z, F1):
    blank, derivative = z
    return np.real(derivative / blank) / (3 * np.log(F1))


def flux(r, metric):
    rr, _, tt = metric.T
    integrand = r * r * (rr + 2 * tt)
    volume = ((integrand[:-1] + integrand[1:]) * np.diff(r) / 2).sum()
    surface = r[-1] ** 3 * tt[-1] - r[0] ** 3 * tt[0]
    return (volume - surface) / (r[-1] ** 2 - r[0] ** 2)


def measure(E, mesh, T, q):
    grid = np.array([[0, 0]])
    points = RADII[:, None] * np.array([1, 0])
    F, _, (D, Y) = propagate(mesh, points, T, single=True)
    F1 = F ** (q * q / 16)
    one, two = [], []
    for i, r in enumerate(RADII):
        d, y = D[:, i : i + 1], Y[:, i : i + 1]
        for single, out in [(True, one), (False, two)]:
            if not single:
                d = d + np.roll(d, -1, axis=3)
                y = y + np.roll(y, -1, axis=3)
            value = read(E, grid, r, q, F, d, y, T, single)
            out.append(infer(value, F1)[0])
    one, two = np.array(one), np.array(two)
    # Fit only to single bonds, each averaged with its opposite.
    metric = one @ np.linalg.pinv(fit(D1)).T
    pred = metric @ fit(D2).T
    opposite = (two + np.roll(two, 3, axis=1)) / 2
    H = 16 * q**2 * np.pi * K**2 / (4 * C * (-np.log(F1)))
    area = flux(RADII, metric)
    test = metric.copy()
    test[:, 0] += 2e-3 / RADII
    return dict(
        charge=q,
        wait=T,
        H=H,
        radii=RADII.tolist(),
        one=one.tolist(),
        two=two.tolist(),
        metric=metric.tolist(),
        prediction=pred.tolist(),
        mass_length=area,
        inserted=flux(RADII, test) - area,
        err_projector=np.max(abs(metric * RADII[:, None] / H - [0, 0, 1])),
        err_two=np.max(abs((opposite - pred) * RADII[:, None] / H)),
        err_raw=np.max(abs((two - pred) * RADII[:, None] / H)),
    )


def data():
    E, _, G2, G = grids(1024)
    return {
        key: [measure(E, g, T, q) for T in (334, 392) for q in (-3, 1)]
        for key, g in [("coarse", G2), ("fine", G)]
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    result = data()
    if args.verify:
        check(result, json.loads((HERE / "ruler.json").read_text()))
        print("Verified the two independent angular predictions and volume test.")
    else:
        print(json.dumps(result, indent=2))
