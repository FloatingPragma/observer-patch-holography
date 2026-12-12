"""Spectrum and energy threshold for converting the same nine into a charged product."""

import argparse
from collections import Counter
from fractions import Fraction as F
from itertools import combinations
import json
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

import networkx as nx
import numpy as np

from ..separated_clock import compare as c
from ...row_13.free_threshold import search

HERE = Path(__file__).resolve().parent
S = 10**11


def scale(x):
    return int(x * 10**9 // 1)


def distance(g):
    return nx.floyd_warshall_numpy(g, nodelist=range(80)).astype(int)


def families(g):
    sets = {frozenset([i]) for i in g}
    for _ in range(8):
        sets = {s | {j} for s in sets for i in s for j in g[i] if j not in s}
    yield "connected", sorted(tuple(sorted(s)) for s in sets)
    paths = {tuple(sorted(s)) for p in c.paths(g).tolist() for s in combinations(p, 9)}
    yield "one_gap", sorted(paths)


def scan(m, D, family, exe):
    A = (2 * m.exact * S + m.den) // (2 * m.den)
    assert max(abs(A.flat[i]) for i in range(A.size)) < 6 * S
    assert 2 * 40**2 * 6 * S < 2**63
    words = [*A.flat, *D.flat, len(family), *np.array(family).flat]
    raw = subprocess.check_output([exe], input=" ".join(map(str, words)), text=True)
    bins = [list(map(int, s.split())) for s in raw.splitlines()]
    assert len(bins) == 5 and sum(b[0] for b in bins) == len(family) * 71 * 252
    result = []
    for r in range(1, 6):
        _, best, i, b, u, v, j = min(bins[r - 1 :], key=lambda line: line[1])
        z = tuple(x for x in family[i] if x not in (b, u, v))
        assert min(D[j, list(family[i])]) >= r
        w = m.work((z, tuple(sorted((b, j)))))
        assert abs(18 * S * w - best) <= 72
        lower = F(best - 72, 18 * S)
        assert lower <= w <= lower + F(8, S)
        result.append(
            dict(
                clearance=r,
                tests=sum(t[0] for t in bins[r - 1 :]),
                minimum_lo=scale(lower),
                minimum_hi=scale(w) + 1,
                colours=z,
                lower=[b, j],
                upper=[u, v],
            )
        )
    return result


def run_floors(g, m, D):
    with TemporaryDirectory() as tmp:
        exe = Path(tmp) / "floor"
        subprocess.run(
            ["c++", "-O3", "-std=c++17", str(HERE / "floor.cpp"), "-o", str(exe)],
            check=True,
        )
        return {
            k: dict(supports=len(t), records=scan(m, D, t, exe)) for k, t in families(g)
        }


def configs():
    A = np.array(c.PATH)
    return [
        (tuple(sorted(A[q == 1].tolist())), tuple(sorted(A[q == -3].tolist())))
        for q in c.records(0)[:, :10]
    ]


def radius(D, u):
    z, (a, b) = u
    return max(int(min(D[a, [*z, b]])), int(min(D[b, [*z, a]])))


def spectrum(m, D, inputs):
    unique = sorted(set(inputs))
    n, count, ys = search.compare(m, unique)
    lookup = {x: max(radius(D, y) for y in s) for x, s in zip(unique, ys, strict=True)}
    ranks = [lookup[x] for x in inputs]
    rare = [
        (x, y)
        for x, group in zip(unique, ys, strict=True)
        for y in group
        if radius(D, y) >= 4
    ]
    far = []
    supports = {tuple(s) for _, t in families(m.graph) for s in t}
    for x, (z, pair) in rare:
        for j, k in [pair, pair[::-1]]:
            core = (*z, k)
            if min(D[j, list(core)]) < 4:
                continue
            candidates = [i for i in range(80) if i not in core and D[i, j] >= 4]
            allowed = [
                uv
                for uv in combinations(candidates, 2)
                if tuple(sorted((*core, *uv))) in supports
            ]
            far.append(
                dict(
                    input_indices=[i for i, v in enumerate(inputs) if v == x],
                    colours=z,
                    lower=k,
                    external=j,
                    work=str(m.work(x)),
                    upper_placements=len(allowed),
                    example=allowed[:1],
                )
            )
    return ranks, dict(
        far=far,
        tags=n,
        repriced=count,
        distinct=len(unique),
        matches=sum(map(len, ys)),
        by_clearance=sorted(Counter(ranks).items()),
    )


def run(archive=None):
    g, m = c.input_sphere(archive)
    D = distance(g)
    floors = run_floors(g, m, D)
    inputs = configs()
    W = list(map(m.work, inputs))
    assert max(W) < 2
    ranks, res = spectrum(m, D, inputs)
    out = []
    for duty in [2, 1]:
        w = list(c.weight(duty).values())

        def mass(gate):
            return sum(t for i, t in enumerate(w) if gate(i))

        mean = sum(t * v for t, v in zip(w, W))
        scores = []
        for r in range(1, 6):
            lo = F(
                min(y["records"][r - 1]["minimum_lo"] for y in floors.values()), 10**9
            )
            scores.append(
                dict(
                    clearance=r,
                    min_gap=scale(lo - mean),
                    denied_probability=scale(mass(lambda i: W[i] < lo)),
                    equal_allowed_probability_upper=-scale(
                        -mass(lambda i: ranks[i] >= r)
                    ),
                )
            )
        out.append(dict(duty_x2=duty, N_mean=scale(mean), thresholds=scores))
    return dict(
        manifest_sha256=c.sphere.MANIFESTS["level1"],
        index_sha256=c.launch.PIN,
        path=c.PATH,
        units="work and probabilities floored in billionths, upper endpoints rounded outward",
        floors=floors,
        spectrum=res,
        N_range=[scale(min(W)), scale(max(W)) + 1],
        launches=out,
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    parser = argparse.ArgumentParser()
    parser.add_argument("--write", action="store_true")
    parser.add_argument("--archive", type=Path)
    args = parser.parse_args()
    out = json.dumps(run(args.archive), indent=2) + "\n"
    path = HERE / "result.json"
    if args.write:
        path.write_text(out)
    assert path.read_text() == out
    print("Both supports and all matching energies checked.")
