"""Prospectively test the dihedral correction on two fresh pairs of smaller strains."""

import argparse

import numpy as np

from curvature import dot, gradients
from native import (
    HERE,
    EDGES,
    columns,
    complete,
    digest,
    gibbs,
    native_banks,
    read,
    save,
)
from shape import material, targets

STAMP = "43557694945adce76c0bbbf849eee736fbd0476f022370e45db5a06e80ad2437"
ITEMS = [("ordinary", 0.0)] + [
    (a, t) for a in ("shear", "mixed") for t in (-1 / 128, -1 / 256, 1 / 256, 1 / 128)
]
K = 512
NOFF = 2**48
NWORD = 2**50


def forecast():
    assert digest(HERE / "CURVATURE_DESIGN.md") == STAMP
    ordinary = read("forecast.json")
    out = []
    for panel in ordinary["models"]:
        n = panel["n"]
        e, _, X = columns(n)
        old, coeff = material("ordinary")
        g0, _ = gradients(tuple(map(float, old)))
        m0 = np.array(targets(coeff, e))
        q0 = gibbs(X, m0)[1]
        for name, t in ITEMS:
            lengths, c = material(name, t)
            m = np.array(targets(c, e))
            weights, p, z = gibbs(X, m)
            source = -sum(p * np.log(p)) + sum(q0 * np.log(q0))
            geom = gradients(tuple(map(float, lengths)))[0]
            delta = [a - b for a, b in zip(geom, g0, strict=True)]
            out.append(
                dict(
                    n=n,
                    name=name,
                    t=t,
                    weights=weights.tolist(),
                    logZ=z,
                    finite_entropy=float(source),
                    ordinary_geometric=dot(panel["shape_pressures"], delta),
                    ordinary_edge=dot(
                        panel["force_by_length"],
                        [float(a - b) for a, b in zip(lengths, old, strict=True)],
                    ),
                )
            )
    return dict(
        design=STAMP, original_forecast=digest(HERE / "forecast.json"), rows=out
    )


def acquire():
    rngs = {11: np.random.default_rng(261205), 12: np.random.default_rng(261206)}
    rates = native_banks()[1]
    out = []
    f = read("curvature_forecast.json")
    assert f["design"] == digest(HERE / "CURVATURE_DESIGN.md")
    tags = read("ordinary.json.gz")["reporter"]
    lookup = {n: columns(n) for n in (11, 12)}
    for r in f["rows"]:
        n = r["n"]
        rng = rngs[n]
        lengths, coeff = material(r["name"], r["t"])
        e, _, X = lookup[n]
        q = np.exp(X @ r["weights"] - r["logZ"])
        p = complete(q, coeff)
        full = rng.multinomial(NWORD, p)
        decoded = np.zeros(4096, dtype=np.int64)
        wrong = 0
        for i, k in enumerate(full):
            flip = rng.binomial(k, tags["errors"][(i >> 4) & 1])
            wrong += int(flip)
            decoded[i] += int(k - flip)
            decoded[i ^ 16] += int(flip)
        u = np.arange(4096)
        banks = []
        for i, j in EDGES:
            pi = np.bincount(
                2 * ((u >> i) & 1) + ((u >> j) & 1), weights=p, minlength=4
            )
            ps = rng.multinomial(NOFF, pi, size=K).sum(axis=0)
            signs = [
                rng.multinomial(NOFF, rates[same], size=K).sum(axis=0).tolist()
                for same in (False, True)
            ]
            ticks = rng.binomial(NOFF, 0.5, size=(K, 2)).sum(axis=0)
            banks.append(dict(pair=ps.tolist(), signs=signs, ticks=ticks.tolist()))
        out.append(
            dict(
                n=n,
                name=r["name"],
                t=r["t"],
                reported=decoded.tolist(),
                wrong=wrong,
                edges=banks,
            )
        )
    return dict(
        forecast=digest(HERE / "curvature_forecast.json"),
        seeds=[261205, 261206],
        replicates=K,
        offers_per_replicate=NOFF,
        pair_trials=K * NOFF,
        offers=K * NOFF,
        sector_trials=NWORD,
        edges=EDGES,
        rows=out,
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("stage", choices=("forecast", "held"))
    cli.add_argument("--write", action="store_true")
    args = cli.parse_args()
    compute, name = (
        (forecast, "curvature_forecast.json")
        if args.stage == "forecast"
        else (acquire, "curvature_held.json.gz")
    )
    data = compute()
    save(name, data, args.write)
    print(args.stage, len(data["rows"]), digest(HERE / name))
