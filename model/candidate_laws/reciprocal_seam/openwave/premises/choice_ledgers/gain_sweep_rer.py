"""Row 01 seam gain, second method: the registered RER electric operations on the archived Level 1 sphere.

From the RER root:
    python3 -B model/candidate_laws/reciprocal_seam/openwave/premises/choice_ledgers/gain_sweep_rer.py \
        --archive OBSERVATIONS
OBSERVATIONS is the `observations` folder of release 20261203-electric-seams-v1 (run guide, RUNS.md).

(a) One cell: the executable's 12-port, 30-seam icosahedral cell with the row 01 one-cell preparation
    (double at port 0, vacancy at port 1, supplied +e reference at the compensator port, initial link
    -3 thirds), strict write on seam 0-1 with gain g, a booked full exchange from port 1 to the release
    port, and three source-free face steps h = 1/3.
(b) The complete Level 1 sphere read from the archived neighbors.u32, reverse.u8 and rows.u8 (digests
    checked against the manifest), strict seams from the archived primary decisions, the preparation
    rules of the first method, and the registered operations (repair_terms, swap_term, ElectricField)
    with gain g applied to each term's flux change. Shares no code with the Collider replay.
(c) The booked idle exchanges of the archived Level 1 electric record, out / (charge entering).
Writes gain-sweep-rer.json beside this script.
"""
import argparse
from collections import deque
from dataclasses import replace
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations
import json
import os
from pathlib import Path
import sys

import numpy as np

ROOT = Path(os.environ.get("RER_ROOT") or Path(__file__).resolve().parents[6])
sys.path.insert(0, str(ROOT))
from model.candidate_laws.reciprocal_seam.electric import (  # noqa: E402
    CHARGE_THIRDS, ElectricField, repair_terms, swap_term)
from model.candidate_laws.reciprocal_seam.engine import native_inputs  # noqa: E402
from model.executable_model.carrier import CELL_SEAMS  # noqa: E402

HERE = Path(__file__).resolve().parent
RELEASE, SEED = "20261203-electric-seams-v1", 2026120113
MANIFEST_SHA = "af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3"
INPUTS = ("neighbors.u32", "reverse.u8", "rows.u8", "electric.i8")
GAINS = (F(1), F(1, 2), F(0), F(2))
VAC, UP, DOWN, DBL, COLOUR = 0, 4, 5, 6, 1
ROUTE_HOPS = 3
Q = CHARGE_THIRDS


def show(x):
    x = F(x)
    return str(x.numerator) if x.denominator == 1 else f"{x.numerator}/{x.denominator}"


def level1(observations):
    """Check the manifest and the four material files; return the folder and their digests."""
    folder = Path(observations) / "level1"
    manifest = folder / "manifest.json"
    if sha256(manifest.read_bytes()).hexdigest() != MANIFEST_SHA:
        raise ValueError("Level 1 manifest differs from the release")
    files = json.loads(manifest.read_text())["files"]
    digests = {}
    for name in INPUTS:
        digests[name] = sha256((folder / "material" / name).read_bytes()).hexdigest()
        if digests[name] != files[f"level1/material/{name}"]["sha256"]:
            raise ValueError(name)
    return folder / "material", digests


def gain_apply(field, left, right, term, g):
    """Apply one registered term with its flux change scaled by the gain g."""
    shifted = replace(term, flux=term.prior_flux + g * (F(term.flux) - F(term.prior_flux)))
    field.apply_term(left, right, shifted)


def charge_of(stocks, extra, x):
    return Q[stocks[x]] + extra.get(x, 0)


def residuals(field, stocks, extra, owners):
    div = field.divergence()
    return {x: show(F(div.get(x, 0) - charge_of(stocks, extra, x), 3)) for x in owners
            if div.get(x, 0) != charge_of(stocks, extra, x)}


def reading(field, stocks, extra, region):
    return {"cut": show(F(field.enclosed(region), 3)),
            "enclosed": show(F(sum(charge_of(stocks, extra, x) for x in region), 3))}


def one_cell():
    edges = tuple(CELL_SEAMS)
    assert len(edges) == 30
    nb = {v: {a if b == v else b for a, b in edges if v in (a, b)} for v in range(12)}
    donor, home = 0, 1
    release = min(nb[home] - nb[donor] - {donor})
    compensator = min(nb[donor] - {home, release})
    deform = min(nb[release] - {donor, home, release, compensator})
    faces = [v for v in combinations(range(12), 3) if all(e in edges for e in combinations(v, 2))]
    assert len(faces) == 20
    out = {"cell_seams": len(edges), "donor": donor, "home": home, "release": release, "compensator": compensator,
           "deformation_port": deform, "initial_link_thirds": -3, "face_step": "1/3", "face_steps": 3, "gains": []}
    for g in GAINS:
        rows = []
        for term in repair_terms(DBL, VAC, 0):
            field = ElectricField(edges, {(donor, compensator): -3}, faces=faces)
            stocks = {p: VAC for p in range(12)}
            stocks[donor], stocks[release] = DBL, UP          # weak-upper reference at the release port
            extra = {compensator: 3}                           # supplied +e reference (row 01 one-cell design)
            assert not residuals(field, stocks, extra, range(12))
            gain_apply(field, donor, home, replace(term, prior_flux=field.read(donor, home),
                                                   flux=field.read(donor, home) + term.flux - term.prior_flux), g)
            stocks[donor], stocks[home] = term.left, term.right
            birth = {name: reading(field, stocks, extra, reg) for name, reg in
                     (("port_0", [donor]), ("port_1", [home]), ("ports_0_1", [donor, home]))}
            res_birth = residuals(field, stocks, extra, range(12))
            swap = swap_term(stocks[home], stocks[release], field.read(home, release))
            gain_apply(field, home, release, swap, g)
            stocks[home], stocks[release] = swap.left, swap.right
            regions = (("inner_port_1", [home]), ("release_only", [release]),
                       ("outer_1_release", [home, release]), ("outer_deformed", [home, release, deform]),
                       ("birth_0_1", [donor, home]))
            after = {name: reading(field, stocks, extra, reg) for name, reg in regions}
            stable = True
            for _ in range(3):                                  # source-free face steps h = 1/3
                field.step(F(1, 3))
                stable &= all(reading(field, stocks, extra, reg) == after[name] for name, reg in regions)
            rows.append({"collar": list(term.collar), "stocks_0_1": [term.left, term.right],
                         "probability": show(abs(term.amplitude) ** 2), "after_birth": birth,
                         "gauss_residuals_after_birth_e": res_birth, "after_exchange": after,
                         "gauss_residuals_after_exchange_e": residuals(field, stocks, extra, range(12)),
                         "cuts_unchanged_by_three_face_steps": bool(stable)})
        out["gains"].append({"gain": show(g), "terms": rows})
    return out


def sphere(material):
    graph = np.fromfile(material / "neighbors.u32", dtype="<u4").reshape(80, 3)
    reverse = np.fromfile(material / "reverse.u8", dtype=np.uint8).reshape(80, 3)
    rows = np.fromfile(material / "rows.u8", dtype=np.uint8).reshape(80, 48)
    ports, loads = native_inputs(graph, reverse, rows)
    n = len(loads)
    nbr = {i: sorted(p for _, p in ports[i]) for i in range(n)}
    edges = sorted({(min(i, p), max(i, p)) for i in range(n) for p in nbr[i]})
    decisions = rows[:, 4:7] >> 4
    births = sorted({(i, int(graph[i, s])) for i in range(n) for s in range(3)
                     if decisions[i, s] == 1 and loads[i] == 2})

    def bfs(start, avoid=()):
        dist, parent, order = {start: 0}, {start: None}, deque([start])
        seen = [start]
        while order:
            x = order.popleft()
            for y in nbr[x]:
                if y not in dist and y not in avoid:
                    dist[y], parent[y] = dist[x] + 1, x
                    order.append(y)
                    seen.append(y)
        return dist, parent, seen

    def calibrated(charge, root):
        flux, done = {}, set()
        for start in [root] + list(range(n)):
            if start in done:
                continue
            dist, parent, seen = bfs(start)
            done.update(seen)
            sub = {x: F(charge.get(x, 0)) for x in seen}
            assert sum(sub.values()) == 0, "non-neutral component"
            for x in sorted(seen, key=lambda v: -dist[v]):
                p = parent[x]
                if p is not None:
                    flux[(x, p)] = sub[x]
                    sub[p] += sub[x]
        return ElectricField(edges, flux)

    results = []
    for a, b in births:
        dist, parent, _ = bfs(a, avoid={b})
        stop = min(x for x, d in dist.items() if d == ROUTE_HOPS)
        route = [stop]
        while route[-1] != a:
            route.append(parent[route[-1]])
        route.reverse()
        alld, _, _ = bfs(a)
        blocked = {a, b, *route, *nbr[a], *nbr[b], *nbr[stop]}
        comps = [x for x, _ in sorted(((x, d) for x, d in alld.items() if x not in blocked),
                                     key=lambda t: (-t[1], t[0]))[:3]]
        stocks0 = {x: (VAC if loads[x] == 0 else UP) for x in range(n)}
        stocks0[a], stocks0[b] = DBL, VAC
        for c in comps:
            stocks0[c] = COLOUR
        charge0 = {x: Q[s] for x, s in stocks0.items()}
        entry = {"birth": {"double": a, "vacancy": b}, "route": route, "stop": stop,
                 "compensators": comps, "gains": []}
        for g in GAINS:
            rows_out = []
            for term in repair_terms(DBL, VAC, 0):
                field = calibrated(charge0, a)
                stocks = dict(stocks0)
                assert not residuals(field, stocks, {}, range(n))
                prior = field.read(a, b)
                gain_apply(field, a, b, replace(term, prior_flux=prior, flux=prior + term.flux - term.prior_flux), g)
                stocks[a], stocks[b] = term.left, term.right
                birth = {name: reading(field, stocks, {}, reg) for name, reg in
                         (("endpoint_double", [a]), ("endpoint_vacancy", [b]), ("both_endpoints", [a, b]))}
                for x, y in zip(route, route[1:]):
                    swap = swap_term(stocks[x], stocks[y], field.read(x, y))
                    gain_apply(field, x, y, swap, g)
                    stocks[x], stocks[y] = swap.left, swap.right
                receivers = {"near_birth_region": reading(field, stocks, {}, [a, b]),
                             "far_stop": reading(field, stocks, {}, [stop])}
                rows_out.append({"collar": list(term.collar), "stocks_double_vacancy_ends": [term.left, term.right],
                                 "probability": show(abs(term.amplitude) ** 2), "after_birth": birth,
                                 "receivers_after_route": receivers,
                                 "gauss_residuals_after_route_e": residuals(field, stocks, {}, range(n))})
            entry["gains"].append({"gain": show(g), "terms": rows_out})
        results.append(entry)
    return {"enrolled_seams": len(edges), "route_hops": ROUTE_HOPS, "strict_births_from_archive": [list(x) for x in births],
            "births": results}


def archived_gain(material):
    """The release's producer writes a booked reading as the prior seam value plus the charge entering."""
    e = np.fromfile(material / "electric.i8", dtype=np.int8).reshape(80, 8)
    graph = np.fromfile(material / "neighbors.u32", dtype="<u4").reshape(80, 3)
    ratios, zero = [], 0
    for i in range(80):
        s = int(e[i, 7])
        if s < 0:
            continue
        p = int(graph[i, s])
        entering = int(e[p, 5]) - int(e[i, 5])          # charge entering i when the labels swap
        out = int(e[i, 3])
        assert int(e[i, 4]) == 0                         # the inverse exchange restores the link
        if entering == 0:
            assert out == 0
            zero += 1
        else:
            ratios.append(F(out, entering))
    return {"booked_exchange_endpoints": len(ratios) + zero, "nonzero_endpoints": len(ratios),
            "zero_endpoints": zero, "distinct_out_over_entering": sorted({show(r) for r in ratios})}


def main():
    cli = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    cli.add_argument("--archive", required=True, help="observations folder of the release")
    material, digests = level1(cli.parse_args().archive)
    result = {"schema": "reciprocal-seam.choice-ledgers.gain-sweep-rer.v1", "release": RELEASE, "seed": SEED,
              "level1_manifest_sha256": MANIFEST_SHA, "input_sha256": digests,
              "charge_thirds": list(Q), "gains": [show(g) for g in GAINS],
              "preparation": "neutral spectators (vacancy for home load 0, weak upper otherwise); three colour "
                             "stocks on the farthest owners outside every cut; field calibrated DE = rho on a "
                             "spanning tree rooted at the double end",
              "one_cell": one_cell(), "level1_sphere": sphere(material),
              "archived_level1_booked_exchanges": archived_gain(material)}
    (HERE / "gain-sweep-rer.json").write_text(json.dumps(result, indent=1) + "\n")
    oc = result["one_cell"]
    print("one cell: donor", oc["donor"], "home", oc["home"], "release", oc["release"], "compensator", oc["compensator"])
    for g in oc["gains"]:
        for t in g["terms"]:
            ab, ae = t["after_birth"], t["after_exchange"]
            print(f"  g={g['gain']} stocks {t['stocks_0_1']} p={t['probability']}: "
                  f"[0]={ab['port_0']['cut']}({ab['port_0']['enclosed']}) [1]={ab['port_1']['cut']}({ab['port_1']['enclosed']}) "
                  f"[01]={ab['ports_0_1']['cut']} | after swap inner={ae['inner_port_1']['cut']}({ae['inner_port_1']['enclosed']}) "
                  f"release={ae['release_only']['cut']}({ae['release_only']['enclosed']}) outer={ae['outer_1_release']['cut']} "
                  f"deformed={ae['outer_deformed']['cut']} faces-stable={t['cuts_unchanged_by_three_face_steps']} "
                  f"G={t['gauss_residuals_after_exchange_e']}")
    print("archived booked exchanges:", result["archived_level1_booked_exchanges"])
    print("sphere births:", result["level1_sphere"]["strict_births_from_archive"])


if __name__ == "__main__":
    main()
