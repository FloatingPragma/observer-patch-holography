"""Freeze geometry-only held predictions from independent ordinary observer counts."""

import argparse
import math
import numpy as np

from curvature import gradients, parallel_test
from native import DIGEST, EDGES, HERE, NPAIR, columns, digest, gibbs, read, save
from shape import edge_group, material, panels, targets


def marginal(raw, n):
    if n == 12:
        return np.array(raw, float) / sum(raw)
    u = np.arange(4096)
    return np.bincount((u & 15) | ((u >> 5) << 4), weights=raw, minlength=2048) / sum(
        raw
    )


def collect():
    data = read("ordinary.json.gz")
    assert data["protocol"] == DIGEST and len(data["rows"]) == 2
    rows = []
    for r in data["rows"]:
        n = r["n"]
        edges, masks, X = columns(n)
        ind = [EDGES.index(e) for e in edges]
        pair = [r["edges"][i]["pair"] for i in ind]
        means = np.array([(p[0] + p[3] - p[1] - p[2]) / NPAIR for p in pair])
        lam, q, z = gibbs(X, means)
        empirical = marginal(r["reported"], n)
        base, coeff = material("ordinary")
        m0 = np.array(targets(coeff, edges))
        ordinary_tilt, _, lZ0 = gibbs(X, m0, empirical)
        # Length=(constant)+(9/32) * the pair correlation.
        pressure = [
            -32
            / 9
            * sum(v for v, e in zip(lam, edges, strict=True) if edge_group(e) == j)
            for j in range(3)
        ]
        lengths = tuple(map(float, base))
        geom, G = gradients(lengths)
        poly, disc, roots, split = parallel_test(lengths, pressure)
        predictions = []
        for name, t in panels()[1:]:
            length, c = material(name, t)
            m = np.array(targets(c, edges))
            tilt, pred, lZ = gibbs(X, m, empirical)
            # Ordinary data alone predict the finite correction. The
            # geometry determines the held m; no held sample is loaded.
            dH = -lam @ (m - m0) + (lZ - tilt @ m) - (lZ0 - ordinary_tilt @ m0)
            score = -lam @ (m - m0)
            area, volume, curv = gradients(tuple(map(float, length)))[0]
            predictions.append(
                dict(
                    name=name,
                    t=t,
                    tilt=tilt.tolist(),
                    tilted_log_normalization=lZ,
                    modular=float(score),
                    entropy=float(dH),
                    divergence_difference=float(score - dH),
                    A=area,
                    V=volume,
                    C=curv,
                    half_belt_parallel_area=area
                    + lengths[2] * curv
                    + math.pi * lengths[2] ** 2,
                    pressure_times_delta_length=sum(
                        v * (float(x) - b)
                        for v, x, b in zip(pressure, length, lengths, strict=True)
                    ),
                )
            )
        rows.append(
            dict(
                n=n,
                ordinary_inferred_weights=lam.tolist(),
                ordinary_log_partition=z,
                force_by_length=pressure,
                C_gradient=G[2],
                scalar_determinant_polynomial=poly,
                discriminant=disc,
                nonnegative_roots_and_prices=roots,
                shape_pressures=split,
                forecasts=predictions,
            )
        )
    return dict(
        design=DIGEST, ordinary_sha256=digest(HERE / "ordinary.json.gz"), models=rows
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--write", action="store_true")
    result = collect()
    save("forecast.json", result, cli.parse_args().write)
    for x in result["models"]:
        dx = next(
            v for v in x["forecasts"] if v["name"] == "shear" and v["t"] == 1 / 32
        )
        print(
            x["n"],
            "pre-outcome positive shear forecast",
            dx["entropy"],
            "ordinary pressure",
            x["force_by_length"],
            "offset roots",
            x["nonnegative_roots_and_prices"],
        )
    print("Forecast hash", digest(HERE / "forecast.json"))
