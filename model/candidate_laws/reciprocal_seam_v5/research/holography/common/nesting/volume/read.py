"""At fixed exposure compare changes of the six nested exit counts."""

import json
from pathlib import Path

import numpy as np
from flint import ctx

from ...contraction import survey
from .. import compare
from ..forecast.issue import RADII

HERE = Path(__file__).resolve().parent
HORIZON = 32


def settings(reg):
    net = survey.response.tree(reg)
    c = 1113
    _centre, route, steps, _ = survey.response.topology(net, c)
    signs = {k: s for _, _, k, s in route}
    assert signs[11] == 1
    pieces = [[net["sites"].index(i) for i in compare.sites_at(r)] for r in RADII]
    return (net, c, [], [], [], signs, steps), pieces


def measured(info, pieces, f, j):
    M = survey.transition(info, f, j)
    data = []
    for indices in pieces:
        K = M[np.ix_(indices, indices)]
        n = len(indices)
        v = np.ones(n)
        trace = []
        for _ in range(HORIZON):
            v = K @ v
            trace.append(n - v.sum())
        data.append(trace)
    return np.array(data).T


def assess(a, b, d):
    p = (d - 1) / (2 * d - 1)
    ref = (1 - p) * a + p * b
    deficit = a - b
    verdict = {}
    for mode, r in (
        ("fitted", np.broadcast_to(list(map(float, RADII)), ref.shape)),
        ("counts", ref ** (1 / 3)),
    ):
        asc = (np.diff(r, axis=1) > 1e-12).all(axis=1)
        dr = np.diff(np.log(r), axis=1)
        D = deficit / r**2
        u = np.diff(D, axis=1)
        valid = (D[:, 0] > 1e-12) & asc
        diffs = np.diff(u / np.where(dr > 0, dr, 1), axis=1)
        growing = (u > 1e-12).all(axis=1) & valid
        good = (diffs >= -1e-12).all(axis=1) & growing
        verdict[mode] = np.asarray(
            [
                asc,
                D[:, 0] > 1e-12,
                (u[:, 0] > 1e-12) & (dr[:, 0] > 0) & (D[:, 0] > 1e-12),
                valid & (D[:, -1] - D[:, 0] > 1e-12),
                growing,
                good,
            ],
            int,
        )
    return verdict


def scan():
    reg, words, rows, digests = compare.sharp.replay()
    pairs, _, _ = compare.sharp.holding(words, rows)
    info, pieces = settings(reg)
    result = {}
    for j in (-4, 4, 0):
        counts = {}
        observed = {}
        for i, k, d in pairs:
            a, b = (measured(info, pieces, words[t], j) for t in (i, k))
            v = assess(a, b, d)
            if k == 340:
                observed = {
                    "absent": a.round(14).tolist(),
                    "transfer": b.round(14).tolist(),
                    "good": {m: x[-1].tolist() for m, x in v.items()},
                }
            for m, z in v.items():
                counts[m] = counts.get(m, 0) + z
        result[str(j)] = {
            "count": {m: t.tolist() for m, t in counts.items()},
            "archive_pair": observed,
        }
    return {
        "manifest": digests["manifest.json"],
        "cuts": [compare.sites_at(r) for r in RADII],
        "stages": [
            "increasing_radii",
            "inner_deficit",
            "growing_first_two",
            "growing_endpoints",
            "growing_all",
            "convex",
        ],
        "scan": result,
    }


if __name__ == "__main__":
    with ctx.workprec(160):
        record = scan()
    (HERE / "scan.json").write_text(json.dumps(record, indent=2) + "\n")
    for j, r in record["scan"].items():
        for m, t in r["count"].items():
            print(j, m, np.sum(t, axis=1), np.nonzero(t[-1])[0] + 1)
    print(record["scan"]["-4"]["count"]["fitted"][2])
