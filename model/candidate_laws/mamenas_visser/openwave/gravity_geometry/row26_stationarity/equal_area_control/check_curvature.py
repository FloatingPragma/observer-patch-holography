"""Measure signed dihedral work and compare it with fresh small-strain measurements."""

import math

from checks import (
    calibration,
    coeff_map,
    digest,
    distribution,
    length_bands,
    read,
    word_interval,
    discard,
)
from curvature import dot, gradients
from dihedral import surface_intervals
from shape import edge_group, material
from curvature import cross, det


def check():
    ordinary = read("ordinary.json.gz")
    f = read("curvature_forecast.json")
    old = read("forecast.json")
    obs = read("curvature_held.json.gz")
    assert digest("curvature_forecast.json") == obs["forecast"]
    assert digest("CURVATURE_DESIGN.md") == f["design"] and f[
        "original_forecast"
    ] == digest("forecast.json")
    assert obs["offers"] == 512 * 2**48 and obs["sector_trials"] == 2**50
    for model in old["models"]:
        n = model["n"]
        use, masks, X = coeff_map(n, obs["edges"])
        loc = [obs["edges"][i] for i in use]
        weight = model["shape_pressures"]
        q0, _, _, rad = calibration(
            ordinary["rows"][n - 11], n, loc, masks, X, model, use
        )
        _, J = gradients(tuple(map(float, material("ordinary")[0])))
        denom = det(*J)
        xyz = [cross(J[1], J[2]), cross(J[2], J[0]), cross(J[0], J[1])]
        chart = {}
        for r, p in zip(obs["rows"], f["rows"], strict=True):
            if r["n"] != n:
                continue
            key = (r["name"], r["t"])
            assert key == (p["name"], p["t"]) and p["n"] == n and r["wrong"] == 0
            q, z = distribution(p["weights"], X)
            assert abs(z - p["logZ"]) < 2e-12
            counts = r["reported"] if n == 12 else discard(r["reported"], 4)
            assert sum(counts) == obs["sector_trials"]
            observed, h, _ = word_interval(counts, q)
            bands, A, V = length_bands(r, obs)
            C, work = surface_intervals(bands, weight)
            length, coeff = material(*key)
            true, G = gradients(tuple(map(float, length)))
            assert all(b.covers(y) for b, y in zip((A, V, C), true, strict=True))
            assert work.covers(dot(weight, true))
            exact = -sum(a * math.log(a) for a in q) + sum(a * math.log(a) for a in q0)
            assert abs(exact - p["finite_entropy"]) < 2e-12
            chart[key] = dict(
                C=C, work=work, H=h, estimate=observed, source=exact, geom=true
            )
        for name in ("shear", "mixed"):
            trunc = []
            for t in (1 / 128, 1 / 256):
                a, b = chart[name, -t], chart[name, t]
                sr = (b["H"] - a["H"]) / (2 * t)
                wr = (b["work"] - a["work"]) / (2 * t)
                c = (b["C"] - a["C"]) / (2 * t)
                de = [
                    (u - v) / (2 * t) for u, v in zip(b["geom"], a["geom"], strict=True)
                ]
                equiv = [
                    sum(v * column[j] for v, column in zip(de, xyz, strict=True))
                    / denom
                    for j in range(3)
                ]
                calrad = (
                    rad
                    / (9 / 32)
                    * math.sqrt(sum(equiv[edge_group(e)] ** 2 for e in loc))
                    + 3e-8
                )
                actual = (b["source"] - a["source"]) / (2 * t)
                geometric = dot(weight, de)
                rem = actual - geometric
                trunc.append(abs(rem))
                assert (
                    sr.covers(actual)
                    and wr.covers(geometric)
                    and (sr - wr).low <= rem + calrad
                    and (sr - wr).high >= rem - calrad
                )
                if name == "shear":
                    assert (
                        c.high < 0
                        and (b["C"] - a["C"]).high < 0
                        and wr.high < 0
                        and sr.high < 0
                    )
                print(
                    "Fresh",
                    n,
                    name,
                    t,
                    "curvature slope",
                    c.pair(),
                    "geometry work",
                    wr.pair(),
                    "score calibration margin",
                    calrad,
                    "material slope",
                    sr.pair(),
                    "observed",
                    (b["estimate"] - a["estimate"]) / (2 * t),
                    "finite remainder",
                    rem,
                )
            assert trunc[1] < 0.6 * trunc[0]
    print("Fresh dihedral correction checks passed.")


if __name__ == "__main__":
    check()
