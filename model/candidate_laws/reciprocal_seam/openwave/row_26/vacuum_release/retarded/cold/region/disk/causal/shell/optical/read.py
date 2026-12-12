"""Three calibrated disk scores for the optical and spatial comparison."""

import argparse
import json
from pathlib import Path

from ..stress.pooled import pool

base = pool.base
s = base.s
HERE = Path(__file__).parent
CUTS = (8, 12, 16)


def read(sector, kernels):
    a, b, d = map(s.nominal, CUTS)
    forms = [base.modes(i, sector, kernels) for i in CUTS]
    W = base.work(sector, kernels[2])
    J = {str(g): pool.weight(d / a, 2 * (1 - base.arb(1) / g**2)) for g in (2, 3, 4, 5)}
    rows = []
    for q, p in base.launches(sector):
        u, v, w = [q.transpose() * A * q + p.transpose() * B * p for A, B in forms]
        left = (b * v - a * u) / (b * b - a * a)
        right = (d * w - b * v) / (d * d - b * b)
        total = (d * w - a * u) / (d * d - a * a)
        L = u / a
        result = {}
        matrices = {"left": left, "right": right, "difference": right - left}
        matrices.update({g: L - 2 * (total - L) / j for g, j in J.items()})
        for key, mat in matrices.items():
            bound = s.record(mat, W)
            result[key] = [bound["lower"], bound["upper"]]
            if key == "difference":
                result["signs"] = []
                for end in bound["ends"]:
                    x = base.arb_mat([[y] for y in end["stream"]])
                    z = (x.transpose() * mat * x)[0, 0] / (x.transpose() * W * x)[0, 0]
                    result["signs"].append(1 if z > 0 else -1 if z < 0 else 0)
            if sector == (0, 1):
                result["central_" + key] = round(float(mat[0, 0] / W[0, 0]), 10)
        if sector == (0, 1):
            # A fixed gain at each cut cannot turn three independent
            # triples into a single affine family in radius squared.
            matrix = base.arb_mat(
                [
                    [
                        V[j, j] / R / W[j, j]
                        for V, R in zip((u, v, w), (a, b, d), strict=True)
                    ]
                    for j in range(3)
                ]
            )
            det = matrix.det()
            assert abs(det) > 0 and det.rel_accuracy_bits() > 60
            result["three_preparations"] = [
                [round(float(x), 12) for x in row] for row in matrix.tolist()
            ]
            result["determinant"] = float(det)
            assert (right - left)[0, 0] < 0
        rows.append(result)
    return rows


def run():
    out = {}
    with base.ctx.workdps(165):
        for period in (192, 384):
            kernels = s.d.kernels(period, 16, price=True)
            out[str(period)] = {
                f"{ell},{p}": read((ell, p), kernels)
                for ell, p in s.SPLIT
                if p == 1 or ell in (0, 3)
            }
    return out


if __name__ == "__main__":
    cli = argparse.ArgumentParser()
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    if not __debug__:
        raise RuntimeError("Assertions required")
    data = run()
    if args.verify:
        assert data == json.loads((HERE / "readings.json").read_text())
        print("Verified three cuts in every symmetry sector.")
    else:
        print(json.dumps(data, indent=2))
