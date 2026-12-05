"""Row 22 reading: colour-sector work difference against separation on the complete Level 2 sphere.

Run from the RER root:
    OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -B \
        model/candidate_laws/reciprocal_seam/openwave/premises/fractional_endpoints/colour_work.py

Uses the registered operations (electric.repair_terms, electric.swap_term, ElectricField.step) and the registered
row 22 work reader (openwave/row_22/field_control.WorkReader: field budget U(E,B) and local booking payments).
Declared choices: the opening field is the archived primary flux change (the registered archive reference R0); the
background relabels every settled colour owner as an upper weak stock (a colour-free background); stock A is pinned
at the lower endpoint of each of the first five strict births; stock C starts on an enrolled neighbour and is
carried away along a shortest enrolled path by booked full exchanges, with two face steps h = 1/3 after each.
Every one of the nine colour words (cA, cC) is run; any colour state of the pair is a superposition of these words
at fixed positions. Readers: (i) the electric work and budget; (ii) the registered material meter
H = sum over seams of [8(n_u - n_v)^2 + (I - S_uv)/2] at pinned positions (COLOUR_CHANNEL.md). The closed-form value
kappa C2(R) d of a colour link of kappa = 1/2 per seam is written beside them; it enters neither reader.
Writes colour-work.json beside this file.
"""
import hashlib
import json
import os
import sys
from collections import Counter, deque
from fractions import Fraction
from itertools import permutations, product
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import sympy as sp

ROOT = Path(os.environ.get("RER_ROOT") or Path(__file__).resolve().parents[6])
sys.path.insert(0, str(ROOT))

from model.candidate_laws.reciprocal_seam.electric import repair_terms, swap_term  # noqa: E402
from model.candidate_laws.reciprocal_seam.openwave.row_22.field_control import WorkReader  # noqa: E402

RUN = ROOT / "model/candidate_laws/reciprocal_seam/runs/level2-seed2026120113.npz"
OUT = Path(__file__).resolve().parent / "colour-work.json"
RELEASE = "20261203-electric-seams-v1"
SEED = 2026120113
COLOURS = (1, 2, 3)
LOAD = {0: 0, 1: 1, 2: 1, 3: 1, 4: 1, 5: 1, 6: 2}
FACE_STEP = Fraction(1, 3)


def relabelling_check():
    """Every registered two-port operation on all 49 sharp inputs commutes with every colour relabelling."""
    checks = failures = 0
    for sigma in permutations(COLOURS):
        relabel = {0: 0, 4: 4, 5: 5, 6: 6, **dict(zip(COLOURS, sigma))}
        for left, right in product(range(7), repeat=2):
            for flux in (0, Fraction(2, 3), -5):
                for op in (repair_terms, lambda l, r, f: (swap_term(l, r, f),)):
                    a = op(left, right, flux)
                    b = op(relabel[left], relabel[right], flux)
                    mapped = sorted((relabel[t.left], relabel[t.right], t.flux, str(t.amplitude), t.collar) for t in a)
                    other = sorted((t.left, t.right, t.flux, str(t.amplitude), t.collar) for t in b)
                    checks += 1
                    failures += int(mapped != other)
    return {"checks": checks, "failures": failures,
            "scope": "6 colour relabellings x 49 ordered inputs x 3 incoming fluxes x {primary repair, booked full exchange}"}


def level2_chart(z):
    g, rev, rows, el = z["neighbors"].astype(int), z["reverse"].astype(int), z["primary_rows"], z["electric"].astype(int)
    n = len(rows)
    edges, initial, nbrs = [], {}, {v: set() for v in range(n)}
    for a in range(n):
        for s in range(3):
            b = int(g[a, s])
            if a < b and (rows[a, 4 + s] >> 4) != 3:
                edges.append((a, b))
                initial[(a, b)] = Fraction(int(el[a, s]))
                nbrs[a].add(b)
                nbrs[b].add(a)
    # faces: leave through slot s, arrive at back slot t, leave the peer through (t + 1) % 3
    seen, faces = set(), []
    for a in range(n):
        for s in range(3):
            if (a, s) in seen:
                continue
            cyc, x, sl = [], a, s
            while (x, sl) not in seen:
                seen.add((x, sl))
                cyc.append(x)
                x, sl = int(g[x, sl]), (int(rev[x, sl]) + 1) % 3
            faces.append(tuple(cyc))
    eset = set(edges)
    enrolled = tuple(f for f in faces if all((min(u, w), max(u, w)) in eset for u, w in zip(f, f[1:] + f[:1])))
    settled = {}
    for v in range(n):
        q = int(el[v, 6])
        settled[v] = {0: 4 if rows[v, 1] == 1 else 0, -3: 5 if rows[v, 1] == 1 else 6, 1: 4}[q]  # colour -> upper weak
    return SimpleNamespace(n=n, edges=edges, initial=initial, neighbors=nbrs, faces=enrolled,
                           owners=tuple(range(n)), all_faces=len(faces)), settled


def shortest_path(chart, a, length):
    parent, dist, q = {a: None}, {a: 0}, deque([a])
    while q:
        x = q.popleft()
        for y in sorted(chart.neighbors[x]):
            if y not in parent:
                parent[y], dist[y] = x, dist[x] + 1
                q.append(y)
    far = [v for v, d in dist.items() if d == length]
    if not far:
        return None
    route = [min(far)]
    while route[-1] != a:
        route.append(parent[route[-1]])
    return route[::-1]


def gell_mann():
    l = [sp.zeros(3) for _ in range(8)]
    l[0][0, 1] = l[0][1, 0] = 1
    l[1][0, 1], l[1][1, 0] = -sp.I, sp.I
    l[2][0, 0], l[2][1, 1] = 1, -1
    l[3][0, 2] = l[3][2, 0] = 1
    l[4][0, 2], l[4][2, 0] = -sp.I, sp.I
    l[5][1, 2] = l[5][2, 1] = 1
    l[6][1, 2], l[6][2, 1] = -sp.I, sp.I
    l[7][0, 0] = l[7][1, 1] = 1 / sp.sqrt(3)
    l[7][2, 2] = -2 / sp.sqrt(3)
    return [-(m / 2).conjugate() for m in l]  # the single load carries the dual module


SECTORS = {"antisymmetric": {(1, 2): sp.sqrt(2) / 2, (2, 1): -sp.sqrt(2) / 2},
           "symmetric": {(1, 2): sp.sqrt(2) / 2, (2, 1): sp.sqrt(2) / 2}}


def pair_casimir(state):
    T, I3, total = gell_mann(), sp.eye(3), sp.zeros(9)
    for t in T:
        G = sp.kronecker_product(t, I3) + sp.kronecker_product(I3, t)
        total += G * G
    v = sp.zeros(9, 1)
    for (i, j), amp in state.items():
        v[3 * (i - 1) + (j - 1)] = amp
    return sp.nsimplify(sp.simplify((v.H * total * v)[0]))


def material_meter(chart, labels_by_word, state, movable):
    """<H> for H = sum over seams of [8(n_u - n_v)^2 + (I - S_uv)/2] on a superposition of sharp configurations."""
    words = list(state)
    total = Fraction(0)
    for a, b in chart.edges:
        la, lb = labels_by_word[words[0]][a], labels_by_word[words[0]][b]
        total += 8 * (LOAD[la] - LOAD[lb]) ** 2 + Fraction(1, 2)
        overlap = 0
        for w, amp in state.items():
            cfg = labels_by_word[w]
            swapped = (cfg[b], cfg[a])
            for w2, amp2 in state.items():
                cfg2 = labels_by_word[w2]
                if (cfg2[a], cfg2[b]) == swapped and all(cfg2[v] == cfg[v] for v in movable - {a, b}):
                    overlap += sp.conjugate(amp2) * amp
        total -= Fraction(str(sp.nsimplify(overlap))) / 2
    return total


def run_pair(chart, background, x, path, c2, face_steps=2):
    """Stock A pinned at x, stock C carried along path[1:], all nine colour words through the registered WorkReader."""
    histories = {}
    D = len(path) - 1
    for cA, cC in product(COLOURS, repeat=2):
        reader = WorkReader(SimpleNamespace(edges=chart.edges, faces=chart.faces, owners=chart.owners,
                                            neighbors=chart.neighbors, donor=path[1]), cC, chart.initial)
        reader.stocks = dict(background)
        reader.stocks[x] = cA
        reader.stocks[path[1]] = cC
        before = reader.budget()
        rec = []
        for d in range(1, D + 1):
            if d > 1:
                reader.book(path[d - 1], path[d])
                for _ in range(face_steps):
                    reader.field.step(FACE_STEP)
            rec.append((reader.work, reader.budget() - before, tuple(reader.field.read(a, b) for a, b in chart.edges)))
        histories[(cA, cC)] = rec
    first = histories[(1, 1)]
    identical = all(h == first for h in histories.values())
    rows = []
    for d in range(1, D + 1):
        labels = {}
        for w in product(COLOURS, repeat=2):
            cfg = dict(background)
            cfg[x], cfg[path[d]] = w
            for k in range(1, d):  # spectators displaced along the path by the earlier exchanges
                cfg[path[k]] = background[path[k + 1]]
            labels[w] = cfg
        H = {name: material_meter(chart, labels, st, {x, path[d]}) for name, st in SECTORS.items()}
        link = {name: Fraction(1, 2) * Fraction(str(c2[name])) * d for name in SECTORS}
        rows.append({"separation_hops": d, "electric_work": str(first[d - 1][0]),
                     "budget_change": str(first[d - 1][1]),
                     "work_difference_between_colour_words": "0" if identical else "differs",
                     "material_H_antisymmetric_minus_symmetric": str(H["antisymmetric"] - H["symmetric"]),
                     "closed_form_link_value_antisymmetric_minus_symmetric":
                         str(link["antisymmetric"] - link["symmetric"])})
    return identical, rows


def main():
    raw = RUN.read_bytes()
    with np.load(RUN, allow_pickle=False) as z:
        chart, background = level2_chart(z)
        rows, g = z["primary_rows"], z["neighbors"].astype(int)
    anchors = [a for a in range(chart.n) for s in range(3) if (rows[a, 4 + s] >> 4) == 1 and a < g[a, s]]
    c2 = {name: pair_casimir(st) for name, st in SECTORS.items()}
    results = []
    for x in anchors[:5]:
        path = shortest_path(chart, x, 8)
        if path is None:
            continue
        identical, table = run_pair(chart, background, x, path, c2)
        results.append({"anchor": int(x), "path": [int(v) for v in path],
                        "nine_colour_words_identical_field_work_budget": identical, "rows": table})
    count = lambda key: {f"{d}:{v}": c for (d, v), c in sorted(
        Counter((r["separation_hops"], r[key]) for res in results for r in res["rows"]).items())}
    report = {"release": RELEASE, "seed": SEED,
              "inputs": {"run_file": "runs/level2-seed2026120113.npz", "run_file_sha256": hashlib.sha256(raw).hexdigest()},
              "sphere": "Level 2, electric shot 0, archived primary flux change as opening field",
              "face_step_h": str(FACE_STEP), "face_steps_after_each_exchange": 2,
              "faces_traced": chart.all_faces, "faces_fully_enrolled": len(chart.faces),
              "relabelling_check": relabelling_check(), "pair_casimirs": {k: str(v) for k, v in c2.items()},
              "closed_form_link_note": "kappa C2(R) d with kappa = 1/2; computed beside the readers, read by neither",
              "paths": results,
              "material_difference_by_separation": count("material_H_antisymmetric_minus_symmetric")}
    OUT.write_text(json.dumps(report, indent=1) + "\n")
    print(json.dumps({k: v for k, v in report.items() if k != "paths"}, indent=1))
    for res in results:
        print(res["anchor"], res["nine_colour_words_identical_field_work_budget"],
              [(r["separation_hops"], r["electric_work"], r["material_H_antisymmetric_minus_symmetric"]) for r in res["rows"]])


if __name__ == "__main__":
    main()
