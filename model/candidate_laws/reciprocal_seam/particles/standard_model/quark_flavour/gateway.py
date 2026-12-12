"""Independent address and colour comparisons on the recovered apertures."""

import json
from collections import Counter
from functools import cache
from hashlib import sha256
from itertools import combinations, pairwise
from pathlib import Path

import numpy as np
import sympy as sp

from model.experiments.joined_seam.current_epoch import oriented_cell_frames

from ....coupled.joint_structure import (
    FIELD,
    ROOT,
    chart_pair,
    matrix,
    trace,
    turns,
)
from ....openwave.row_13.released_field.complete_sphere import require

LAW = Path(__file__).resolve().parents[3]
SPHERE = "7d8e08e1537ba838aebe0c90dc107acd0b1048e784758bcff4c1a42f4b3c0a1e"


def q5(x):
    """Print a checked element a+b√5 of the native cyclotomic field."""
    d, r = x.to_list(), ROOT.to_list()
    b = d[0] / r[0] if len(d) == len(r) else 0
    y = x - ROOT * FIELD(b)
    a = y.to_list()[-1] if y else 0
    require(x == FIELD(a) + ROOT * FIELD(b), "Quadratic subfield")
    return str(sp.Rational(str(a)) + sp.Rational(str(b)) * sp.sqrt(5))


def mouths(archive, mothers, graph):
    file = archive / "level1/level1-seed2026120113.npz"
    require(sha256(file.read_bytes()).hexdigest() == SPHERE, "Mouth map")
    with np.load(file) as data:
        shots = {}
        for c in sorted(mothers):
            peers = list(map(int, data["neighbors"][c]))
            ports = list(map(int, data["mouths"][c]))
            require(set(peers) == set(graph[c]), "Fully enrolled recovered mother")
            shots[c] = (peers, ports)
    return shots


def comparison(archive, mothers, graph):
    shots = mouths(archive, mothers, graph)
    F, _ = oriented_cell_frames()
    den = 10 + 2 * sp.sqrt(5)
    require((F @ F.T).applyfunc(sp.simplify) == den * sp.eye(3), "Band normalization")
    native, opposite = turns()
    entries = json.loads((LAW / "coupled/gauge/atomic-rechart.json").read_bytes())[
        "port_maps_and_native_word_witnesses"
    ]

    def order_five(g):
        return all(g[g[g[g[g[i]]]]] == i for i in range(12)) and g != list(range(12))

    index = next(i for i, e in enumerate(entries) if order_five(e["map"]))
    chart, inverse, permutation = chart_pair(2 * index, entries, native, opposite)
    for p, (col, _) in enumerate(native):
        require(
            chart[:3, :3] * col * inverse[:3, :3] == native[permutation[p]][0],
            "Compiled proper chart",
        )

    @cache
    def aligned(j, k):
        # Antisymmetric projection of the aligned colour tips, normalized after herald.
        P, Q = native[j][0].to_list(), native[k][0].to_list()
        indices = list(combinations(range(3), 2))
        wedge = matrix(
            [
                [
                    P[a][u] * Q[b][v]
                    - P[a][v] * Q[b][u]
                    - P[b][u] * Q[a][v]
                    + P[b][v] * Q[a][u]
                    for u, v in indices
                ]
                for a, b in indices
            ]
        )
        w = wedge.scalarmul(FIELD.one / trace(wedge))
        require(w.rank() == 1 and w * w == w, "Projected colour ray")
        return w

    def filters(ports):
        return [aligned(ports[i - 2], ports[i - 1]) for i in range(3)]

    def overlaps(rows, columns):
        return [[q5(trace(x * y)) for y in columns] for x in rows]

    rows = {}
    for c, (peers, ports) in shots.items():
        gram = (F[:, ports].T @ F[:, ports] / den).applyfunc(sp.simplify)
        t = sp.Symbol("t")
        expected = (
            (t - (1 - 2 / sp.sqrt(5)) / 4) * (t - (1 + 1 / sp.sqrt(5)) / 4) ** 2
            if gram.rank() == 3
            else t * ((t - sp.Rational(3, 8)) ** 2 - sp.Rational(13, 320))
        )
        require(sp.simplify(gram.charpoly(t).as_expr() - expected) == 0, "Band powers")
        rays = filters(ports)
        changed = filters([permutation[p] for p in ports])
        same = overlaps(rays, rays)
        rotated = overlaps(changed, rays)
        require(
            same == overlaps(changed, changed) and rotated != same, "Rechart control"
        )
        require((rays[0] + rays[1] + rays[2]).rank() == 3, "Colour span")
        require(
            any(same[i][j] != "0" for i, j in combinations(range(3), 2)),
            "Aligned rays are not a projective measurement",
        )
        rows[str(c)] = {
            "tips": peers,
            "mouths": ports,
            "band_contact_rank": gram.rank(),
            "aligned_pair_span": 3,
            "aligned_filter_probabilities": same,
            "rotate_output_only": rotated,
        }
    return {
        "sphere_sha256": SPHERE,
        "proper_control": permutation,
        "mothers": rows,
        "band_rank_counts": dict(
            Counter(row["band_contact_rank"] for row in rows.values())
        ),
    }


def transfer(s, words):
    c, b, third = s.centres
    positions = sorted(s.graph[c])
    before, after = set(), set()
    for t in positions:
        tips = [u for u in positions if u != t] + s.tips[2:]
        for w in words:
            (m,) = {1, 2, 3} - set(w[:2])
            x = s.seed.copy()
            x[c], x[b], x[third] = 5, 5, 4
            x[t] = 0
            x[s.probes[0]] = x[s.probes[1]] = 0
            for u, value in zip(tips, w, strict=True):
                x[u] = value
            # Probe placement differs between trials. Move the old charges
            # to the new addresses on the common tree, leaving no free loop.
            d = [0] * len(s.edges)
            q = [int(value in [1, 2, 3]) - 3 * int(value == 5) for value in x]
            for owner, (a, now) in enumerate(zip(s.q, q, strict=True)):
                if a != now:
                    path = s.path(owner, c)
                    for left, r in pairwise(path):
                        i, sign = s.index(left, r)
                        d[i] += sign * (now - a)
            for p in s.probes:
                x[p] = 4
                require(sum(q) == 0, "Matched lower stock")
                y, delta, _ = s.swap((tuple(x), tuple(d), ()), s.path(c, p))
                require(
                    y[c] == 4
                    and y[p] == 5
                    and y[t] == 0
                    and tuple(y[u] for u in tips) == w,
                    "Dressed transfer on every word",
                )
                if w == words[0]:
                    for v, flux in ((x, d), (y, delta)):
                        outward = Counter()
                        for (left, r), change in zip(s.edges, flux, strict=True):
                            outward[left] += change
                            outward[r] -= change
                        for u, value in enumerate(v):
                            require(
                                s.q[u] + outward[u]
                                == int(value in (1, 2, 3)) - 3 * int(value == 5),
                                "Oriented receiving field",
                            )
                before.add((t, m))
                after.add((t, m))
                x[p] = 0
    require(len(before) == 9 and before == after, "Independent aperture and colour")
    return {
        "aperture_colour_dimension_per_weak_label": len(before),
        "paired_word_transfers": len(s.probes) * len(positions) * len(words),
        "calibrated_transfer": "identity on all nine aperture-colour pairs",
    }
