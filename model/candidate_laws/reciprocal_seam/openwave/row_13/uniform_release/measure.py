"""Replay both charge sectors and the held-out sector/placement cross controls."""

import argparse
import json
from fractions import Fraction as F
from hashlib import sha256
from itertools import pairwise
from pathlib import Path

import networkx as nx
import numpy as np

from ...row_12.production_current.measure import OLD, PROBE, SOURCE, TIPS
from ..charged_floor.measure import HOST, template
from ..gradient_release.cycles import BLANK, native_columns, plan, symbolic
from ..gradient_release.measure import ceiling_root
from ..weak_partner_binding.measure import (
    MANIFESTS,
    Calendar,
    Meter,
    enrollment,
    require,
)

HERE = Path(__file__).resolve().parent
END = HOST
NEUTRAL = tuple({9: 7, 7: 9}.get(x, x) for x in HOST)


def opening_tree(g):
    tree = nx.Graph()
    tree.add_nodes_from(g)
    for a, b in [
        (0, 4),
        (4, 7),
        (7, 6),
        (6, 9),
        (9, 37),
        *((i, j) for i, x, y in SOURCE for j in (x, y)),
        *sorted(g.edges),
    ]:
        if not nx.has_path(tree, a, b):
            tree.add_edge(a, b)
    require(nx.is_tree(tree), "Direct links and all owners")
    return tree


def columns(g, tree, sites):
    edges = sorted(g.edges)
    R = np.zeros((len(sites), len(edges)), dtype=int)
    for j, u in enumerate(sites):
        for a, b in pairwise(nx.shortest_path(tree, u, PROBE)):
            R[j, edges.index(tuple(sorted((a, b))))] = 1 if a < b else -1
    return R


def compile_words(g, sites, events):
    edges = sorted(g.edges)
    require(
        BLANK not in sites and len(sites) == len(set(sites)), "Vacancy for the loop"
    )
    total, root, _chords, steps = plan(g, edges, events, 13, sites)
    trace = sha256()
    for expect, row in zip(events, steps, strict=True):
        word = b"".join(start + cycle * k + start[::-1] for start, cycle, k in row)
        index = symbolic(edges, len(g), word)
        intended = np.zeros_like(index)
        intended[:, sites] = expect.T
        intended[:, BLANK] = -expect.sum(axis=0)
        require(np.array_equal(index, intended), "All signed seam records and labels")
        trace.update(len(word).to_bytes(8, "little"))
        trace.update(word)
    return {
        "root": root,
        "exchanges": total,
        "ordered_programme_sha256": trace.hexdigest(),
    }


def launch(c, initial, final, offset, pre, post):
    n = len(final)
    E = np.zeros((n, len(c.C)), dtype=object)
    B = np.zeros((n, len(c.area)), dtype=object)
    # Batch the exact linear map, pulling the opening records forward through
    # the same intervals. One comparison per tick of the continuing programme.
    for t in range(-10, 11):
        if t <= 0:
            E -= initial @ pre[-t]
        if t == 0:
            E += offset
        if t >= 0:
            E += final @ post[t]
        if t < 10:
            B -= ((E @ c.C) / c.area) * F(1, 3)
            E += (B @ c.C.T) * F(1, 3)
    return E, B


def conditioned(g, c, m, data, layout, sector, paths, program):
    from ..uniform_source import measure as us

    s, src, tree = data
    result = us.move(s, src, layout, tree)
    x = template()
    if sector == 0:
        x[:, :9] = np.where(x[:, :9] == 1, 1, -3 - x[:, :9])
        x[:, 9] = 0
    post = np.zeros((len(x), len(g)), dtype=int)
    post[:, layout] = x
    opening = np.zeros(len(g), dtype=int)
    opening[list(TIPS)] = 1
    opening[[0, 9]] = -3
    before = opening[list(OLD)]
    initial = before @ paths[0]
    offsets = post[:, END] @ paths[1] - initial
    require(
        np.array_equal(offsets @ c.D.T, post - opening), "Divergences of native changes"
    )
    check = {tuple(q): tuple(d) for q, d in zip(post, offsets, strict=True)}
    from ....electric import CHARGE_THIRDS as qtable

    copied = 0
    for (v, d, _), w in result.items():
        if v[layout[-1]] != 4 + sector:
            continue
        require(
            check[tuple(qtable[i] for i in v)] == d and us.norm(w) == 3,
            "Native arrival",
        )
        copied += 1
    require(copied == 81 * 48, "Every output")
    grad = (post @ m.exact @ c.D) * F(1, m.den)
    # Compute only the 10 linear column responses and the single common offset.
    input_rows = np.vstack((np.zeros(10, dtype=int), np.eye(10, dtype=int)))
    drift = input_rows @ paths[1] - initial
    e, b = launch(c, before, input_rows, drift, *program)
    E = s.base + e[0] + post[:, END] @ (e[1:] - e[0])
    B = b[0] + post[:, END] @ (b[1:] - b[0])
    require(
        np.array_equal(E @ c.D.T, post) and not np.any(grad @ c.C),
        "Final Gauss and gradient",
    )

    def price(A, H):
        return (
            np.sum(A * A, axis=1)
            + np.sum(H * H * c.area, axis=1)
            - np.sum((A @ c.C) * H, axis=1) * F(1, 3)
        )

    diff = price(E - grad, B)
    floor = np.sum(grad * grad, axis=1)
    require(
        np.array_equal(price(E, B), diff + floor)
        and min(diff) >= 0
        and max(diff) < F(1, 400),
        "Certificate for every assignment",
    )
    cost = sum(diff + floor) / (18 * len(x))
    unshaped = sum(np.sum((offsets + s.base) ** 2, axis=1)) / (18 * len(x))
    # Moment controls. Disconnect one site, conditioning the replacement only
    # on the minority aperture, and prepare the new minimum field separately.
    control = []
    for i in range(3):
        sub = x[i::3]
        M = sub.T @ sub

        def trial(owners, M=M):
            return F(int(np.sum(M * m.exact[np.ix_(owners, owners)])), 18 * 27 * m.den)

        best = min(
            (trial(y), layout[j], u)
            for j in range(9)
            for u in g
            if u not in layout
            for y in [(*layout[:j], u, *layout[j + 1 :])]
            if not nx.is_connected(g.subgraph(y[:9]))
        )
        control.append([best[1], best[2], str(best[0] - trial(layout))])
    delta = sum(F(v[-1]) for v in control) / 3
    return {
        "layout": layout,
        "charge": sector,
        "native_words_per_collar": copied,
        "uniform_residual_upper": str(ceiling_root(max(diff))),
        "minimum_gradient": str(sum(floor) / (18 * len(x))),
        "released_work": str(cost),
        "decimal": round(float(cost), 12),
        "unshaped": str(unshaped),
        "feedback_at_relaxed_endpoints": control,
        "change_if_resolved": str(delta),
        "all_history_costs_sha256": sha256(repr(list(diff)).encode()).hexdigest(),
    }


def run(archive, ldc):
    from ..uniform_source import measure as us
    from ..weak_partner_binding.measure import HOST as origin
    from ..weak_partner_binding.measure import Direct

    g = enrollment(archive)
    c = Calendar(g, archive)
    m = Meter(g)
    native = native_columns(ldc)
    s = Direct(g, m, native, origin, (0, 9))
    src = us.build(s)
    tree = us.spanning(s)
    require(
        nx.utils.graphs_equal(tree, opening_tree(g))
        and (us.CHARGED, us.NEUTRAL) == (END, NEUTRAL),
        "Transfer convention",
    )
    paths = (columns(g, tree, OLD), columns(g, tree, END))
    word = json.loads((HERE / "word.json").read_text())
    require(tuple(word["addresses"]) == END, "Programme order")
    pre = (
        np.array(
            json.loads((HERE.parent / "gradient_release/impulses.json").read_bytes())[
                "impulses"
            ]
        )
        @ c.C.T
    )
    post = np.array(word["post"]) @ c.C.T
    require(not np.any(pre @ c.D.T) and not np.any(post @ c.D.T), "Circulations")
    before = compile_words(g, OLD, -pre[::-1])
    after = compile_words(g, END, post)
    rows = []
    for layout in (NEUTRAL, END):
        for sector in (0, 1):
            x = conditioned(g, c, m, (s, src, tree), layout, sector, paths, (pre, post))
            rows.append(x)
    return {
        "release": "20261203-electric-seams-v1",
        "level1_manifest_sha256": MANIFESTS["level1"],
        "sphere_sha256": c.digest,
        "wasm_sha256": native["wasm_sha256"],
        "reader_sha256": native["reader_sha256"],
        "before_services": before,
        "after_movement": after,
        "outcomes": rows,
    }


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--archive", type=Path, required=True)
    p.add_argument("--ldc", type=Path)
    p.add_argument("--write", action="store_true")
    args = p.parse_args()
    report = json.loads(json.dumps(run(args.archive, args.ldc)))
    dest = HERE / "readings.json"
    if args.write:
        dest.write_text(json.dumps(report, indent=2) + "\n")
    else:
        require(json.loads(dest.read_text()) == report, "Changed readings")
    for line in report["outcomes"]:
        print(
            line["layout"],
            line["charge"],
            line["decimal"],
            float(F(line["unshaped"])),
            float(F(line["uniform_residual_upper"])),
            float(F(line["change_if_resolved"])),
        )
