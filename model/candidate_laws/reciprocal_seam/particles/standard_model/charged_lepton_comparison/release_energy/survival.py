"""Certify if an entire fixed-charge weak doublet can pass a second comparison with a live field."""

from argparse import ArgumentParser
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations
import json
import math
from pathlib import Path

import networkx as nx
import numpy as np
import sympy as sp

from ..weak_reactions.cascade import CAMERA
from .chart import Patch, key, signed

HERE = Path(__file__).resolve().parent
SCALE = 10**10


def exp_sample(t):
    """Gaussian integer approximation to exp(-it) * SCALE. Prove each coordinate error <1."""
    # Numerical evaluation proposes two integers. The Taylor remainder certifies both.
    assert abs(t) < 6
    x, y = round(SCALE * math.cos(t)), round(-SCALE * math.sin(t))
    degree = 52
    # Horner recurrence p_j=1-i(t/j)p_{j+1}.
    a, b = F(1), F(0)
    for j in reversed(range(1, degree + 1)):
        a, b = 1 + t * b / j, -t * a / j
    error = abs(t) ** (degree + 1) / math.factorial(degree + 1)
    assert (
        abs(a * SCALE - x) + error * SCALE < 1
        and abs(b * SCALE - y) + error * SCALE < 1
    )
    return x, y


def certify(L, phases):
    """An approximate left inverse, checked by Gaussian-integer multiplication and error bounds."""
    x, y = zip(*(exp_sample(t) for t in phases))
    a = np.vstack((L * SCALE, L * np.array(x))).astype(object)
    b = np.vstack((0 * L, L * np.array(y))).astype(object)
    approx = a.astype(float) / SCALE + 1j * b.astype(float) / SCALE
    inverse = np.linalg.pinv(approx)
    c, d = [
        np.rint(z * SCALE).astype(np.int64).astype(object)
        for z in (inverse.real, inverse.imag)
    ]
    # The sum of absolute real and imaginary parts bounds the complex modulus.
    residual = abs(c @ a - d @ b - np.eye(len(phases), dtype=object) * SCALE**2) + abs(
        c @ b + d @ a
    )
    defect = max(sum(row) for row in residual)
    amplification = max(sum(row) for row in abs(c) + abs(d))
    bound = F(int(defect + 2 * len(phases) * amplification), SCALE**2)
    assert bound < F(1, 1000)
    return "1/1000"


def meter(patch, sites, edges, reference, relay=None):
    n = len(sites)
    assert n % 2 == 1
    k = n // 2
    tree = nx.DiGraph(edges)
    assert nx.is_arborescence(tree)
    physical = [(sites[a], sites[b]) for a, b in edges]
    distal = [nx.descendants(tree, y) | {y} for _, y in edges]
    if relay:
        physical = [
            e
            for (x, y), v in zip(physical, relay["relays"], strict=True)
            for e in [(x, v), (v, y)]
        ]
        distal = [d for d in distal for _ in (0, 1)]
        assert [list(e) for e in physical] == relay["physical"]
        assert [sorted(d) for d in distal] == relay["distal"]
    assert all(patch.graph.has_edge(a, b) for a, b in physical)
    oriented = [{key(a, b): signed((a, b))} for a, b in physical]
    gram = sp.Matrix(
        [
            [
                patch.apply(v).get(next(iter(u)), 0) * next(iter(u.values()))
                for v in oriented
            ]
            for u in oriented
        ]
    )
    assert gram == gram.T
    # This point is only a certificate of rank, never a preparation or a tuning of the field.
    sample = [((i * 17 + 16) % 23) - 11 for i in range(len(physical))]
    motion = [F(x) for x in gram @ sp.Matrix(sample)]
    words = list(combinations(range(n), k))
    lower = list(combinations(range(n), k - 1))
    L = np.array([[int(set(y) <= set(w)) for w in words] for y in lower])
    # A frozen field has stacked rank rank(L). Its dimension is checked independently.
    assert sp.Matrix(L @ L.T).det() != 0
    phase = []
    for w in words:
        shift = [
            3 * len(d - set(w)) - a for d, a in zip(distal, reference, strict=True)
        ]
        phase.append(
            sum(v * (v + 2 * x) for v, x in zip(shift, motion, strict=True)) / 108
        )
    defect = certify(L, phase)
    return dict(
        sites=sites,
        edges=edges,
        distal_positive_thirds=reference,
        transverse_rank=gram.rank(),
        test_fluxes=list(map(str, motion)),
        words=len(words),
        lowered_words=len(lower),
        surviving_dimension_parked=len(words) - len(lower),
        live_stacked_rank=len(words),
        left_inverse_error_less_than=defect,
        surviving_dimension_live=0,
    )


def run(collider):
    source = json.loads((HERE.parent / "weak_reactions/precursors.json").read_bytes())
    stars = json.loads((HERE.parent / "spatial_spin/seven.json").read_bytes())
    path = collider / CAMERA
    digest = sha256(path.read_bytes()).hexdigest()
    assert digest == source["camera_sha256"] == stars["archive_camera_sha256"]
    camera = json.loads(path.read_bytes())["nodes"]
    cases = {}
    for i, item in enumerate(source["sources"]):
        line = item["line"]
        patch = Patch(camera, line[3])
        for n in [5, 7, 9]:
            sites = line[3 : 3 + n]
            edges = [(j, j + 1) for j in range(n - 1)]
            assert all(patch.graph.has_edge(a, b) for a, b in zip(line, line[1:]))
            cases[f"line_{i}_length_{n}"] = meter(
                patch, sites, edges, [3 * (n // 2)] * (n - 1)
            )
    for which, item in [
        ("prepared", stars),
        ("archive", stars["archived_three_births"]),
    ]:
        sites = item["core_H_Ai_Ao_Bi_Bo_Ci_Co"]
        patch = Patch(camera, sites[0])
        near = item["nearest"]["distal_positive_thirds"]
        assert sum(near[::2]) == 12
        edges = item["ordered_core_edges"]
        cases[which + "_star"] = meter(patch, sites, edges, near)
    one = cases["line_0_length_5"]
    assert one["transverse_rank"] == 4
    assert (
        one["sites"]
        == json.loads((HERE.parent / "independent_energy/five.json").read_bytes())[
            "path"
        ]
    )
    relay = json.loads(
        (HERE.parent / "independent_energy/seven_relay.json").read_bytes()
    )["layout"]
    assert relay["camera_sha256"] == digest
    cases["relay"] = meter(
        patch, relay["sites"], relay["logical_edges"], relay["offsets"], relay
    )
    return dict(
        manifests=stars["manifests"],
        camera_sha256=digest,
        h="1/3",
        action_unit=18,
        hypotheses="Fixed path dressings, one complete field update, regular transverse wave functions. Same total weak comparison before and after.",
        cases=cases,
    )


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("collider", type=Path)
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    output = json.dumps(run(args.collider), indent=2) + "\n"
    if args.verify:
        assert output == (HERE / "survival.json").read_text()
        print("Verified every path and star rank and the parked controls.")
    else:
        print(output, end="")
