"""Row 01 choice ledger: vary one remaining choice at a time and read the same closed cuts.

From the RER root:
    python3 -B model/candidate_laws/reciprocal_seam/openwave/premises/choice_ledgers/ledger_row01.py \
        --archive OBSERVATIONS
OBSERVATIONS is the `observations` folder of release 20261203-electric-seams-v1 (run guide, RUNS.md).

L1  neutral reference: a constant charge c on every owner of the closed Level 1 sphere, with no
    compensating reference; is a Gauss-calibrated field possible?
L2  charge table Q = s (alpha T3 + Y) + t N on the seven stocks (scale s, isospin weight alpha, load
    shift t in thirds per load), read on the one cell at gain one. Sensitivity only: the tables are
    built from the known solution and the sweep tests no theorem.
L3  balanced preparation on the Level 1 sphere: three compensator placements, one supplied +e instead
    of three colours, and a zero initial field without Gauss calibration, at gains 1, 1/2, 0 and 2.
The registered terms of electric.py supply the stock labels and the flux changes.
Writes ledger-row01.json beside this script.
"""
import argparse
from collections import deque
from fractions import Fraction as F
from hashlib import sha256
import json
import os
from pathlib import Path
import sys

import numpy as np

ROOT = Path(os.environ.get("RER_ROOT") or Path(__file__).resolve().parents[6])
sys.path.insert(0, str(ROOT))
from model.candidate_laws.reciprocal_seam.electric import CHARGE_THIRDS, ElectricField, repair_terms, swap_term  # noqa: E402
from model.candidate_laws.reciprocal_seam.engine import native_inputs  # noqa: E402
from model.executable_model.carrier import CELL_SEAMS  # noqa: E402
from model.experiments.joined_seam.replay import PORT_CHARGES  # noqa: E402

HERE = Path(__file__).resolve().parent
RELEASE, SEED = "20261203-electric-seams-v1", 2026120113
MANIFEST_SHA = "af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3"
INPUTS = ("neighbors.u32", "reverse.u8", "rows.u8")
VAC, UP, DOWN, DBL, COLOUR = 0, 4, 5, 6, 1
LOAD = (0, 1, 1, 1, 1, 1, 2)
Y_THIRDS = (F(0), F(1), F(1), F(1), F(-3, 2), F(-3, 2), F(-3))      # 3Y: d^c = 1/3, L = -1/2, det L = -1
T3_THIRDS = (F(0), F(0), F(0), F(0), F(3, 2), F(-3, 2), F(0))       # 3 T3 on the weak doublet
# Dated sources of the ledger (commit dates read with `git show -s`; issue dates from the issue tracker).
DATED_SOURCES = {
    "issues_733_740_opened": "2026-08-12",
    "SeamChargeContinuity.lean": ["f57b0c8eb", "2026-08-26"],
    "reciprocal_seam_registered": ["df6f9356a", "2026-12-01"],
    "first_row01_commit": ["8d7ebb85f", "2026-12-02"],
    "electric_seam_rule_table_and_electric.py": ["161baf823", "2026-12-03"],
    "thm_hypercharge_label": ["98679e9f3", "2026-03-09"],
    "thm_hypercharge_in_gauge_paper": ["fed8e95b9", "2026-10-28"],
    "one_higgs_branch_Q_equals_T3_plus_Y": ["96df883b3", "2026-07-12"],
    "PORT_CHARGES_of_joined_seam_replay": ["dfd616d94", "2026-12-01"],
    "specification_table_citation_row_01_regional_moments.py": ["45e501368", "2026-12-02"],
}


def show(x):
    x = F(x)
    return str(x.numerator) if x.denominator == 1 else f"{x.numerator}/{x.denominator}"


def table(s=1, alpha=1, t=0):
    return tuple(F(s) * (alpha * T3_THIRDS[k] + Y_THIRDS[k]) + F(t) * LOAD[k] for k in range(7))


def one_cell_birth(tab, gain=F(1)):
    edges = tuple(CELL_SEAMS)
    nb = {v: {a if b == v else b for a, b in edges if v in (a, b)} for v in range(12)}
    donor, home = 0, 1
    release = min(nb[home] - nb[donor] - {donor})
    comp = min(nb[donor] - {home, release})
    out = []
    for term in repair_terms(DBL, VAC, 0):
        charge = {p: F(0) for p in range(12)}
        charge[donor], charge[comp] = tab[DBL], -tab[DBL]               # supplied balancing reference
        field = ElectricField(edges, {(donor, comp): tab[DBL]})
        div = field.divergence()
        assert all(div.get(p, 0) == charge[p] for p in range(12))
        change = tab[term.left] - tab[DBL]                              # charge entering the double end
        field._put(donor, home, field.read(donor, home) + gain * change)
        charge[donor], charge[home] = tab[term.left], tab[term.right]
        out.append({"stocks": [term.left, term.right], "probability": show(abs(term.amplitude) ** 2),
                    "cut_double_end_e": show(F(field.enclosed([donor]), 3)),
                    "cut_vacancy_end_e": show(F(field.enclosed([home]), 3)),
                    "cut_both_e": show(F(field.enclosed([donor, home]), 3)),
                    "enclosed_e": [show(charge[donor] / 3), show(charge[home] / 3)]})
    joint = {}
    for row in out:
        key = f"({row['cut_double_end_e']}, {row['cut_vacancy_end_e']})"
        joint[key] = show(F(joint.get(key, "0")) + F(row["probability"]))
    return {"terms": out, "endpoint_joint": joint}


def sphere_parts(observations):
    folder = Path(observations) / "level1"
    if sha256((folder / "manifest.json").read_bytes()).hexdigest() != MANIFEST_SHA:
        raise ValueError("Level 1 manifest differs from the release")
    files = json.loads((folder / "manifest.json").read_text())["files"]
    digests = {}
    for name in INPUTS:
        digests[name] = sha256((folder / "material" / name).read_bytes()).hexdigest()
        if digests[name] != files[f"level1/material/{name}"]["sha256"]:
            raise ValueError(name)
    material = folder / "material"
    graph = np.fromfile(material / "neighbors.u32", dtype="<u4").reshape(80, 3)
    reverse = np.fromfile(material / "reverse.u8", dtype=np.uint8).reshape(80, 3)
    rows = np.fromfile(material / "rows.u8", dtype=np.uint8).reshape(80, 48)
    ports, loads = native_inputs(graph, reverse, rows)
    nbr = {i: sorted(p for _, p in ports[i]) for i in range(80)}
    edges = sorted({(min(i, p), max(i, p)) for i in range(80) for p in nbr[i]})
    decisions = rows[:, 4:7] >> 4
    births = sorted({(i, int(graph[i, s])) for i in range(80) for s in range(3)
                     if decisions[i, s] == 1 and loads[i] == 2})
    return nbr, edges, loads, births, digests


def bfs(nbr, start, avoid=()):
    dist, parent, q = {start: 0}, {start: None}, deque([start])
    while q:
        x = q.popleft()
        for y in nbr[x]:
            if y not in dist and y not in avoid:
                dist[y], parent[y] = dist[x] + 1, x
                q.append(y)
    return dist, parent


def component_totals(nbr, charge):
    seen, totals = set(), []
    for s in range(80):
        if s in seen:
            continue
        dist, _ = bfs(nbr, s)
        seen |= set(dist)
        totals.append((len(dist), sum(F(charge[x]) for x in dist)))
    return totals


def calibrated(nbr, edges, charge, root):
    flux, done = {}, set()
    for start in [root] + list(range(80)):
        if start in done:
            continue
        dist, parent = bfs(nbr, start)
        done |= set(dist)
        sub = {x: F(charge[x]) for x in dist}
        if sum(sub.values()) != 0:
            return None
        for x in sorted(dist, key=lambda v: -dist[v]):
            if parent[x] is not None:
                flux[(x, parent[x])] = sub[x]
                sub[parent[x]] += sub[x]
    return ElectricField(edges, flux)


def sphere_run(nbr, edges, loads, birth, comps, gain=F(1), calibrate=True, comp_form="three colours"):
    a, b = birth
    dist, parent = bfs(nbr, a, avoid={b})
    stop = min(x for x, d in dist.items() if d == 3)
    route = [stop]
    while route[-1] != a:
        route.append(parent[route[-1]])
    route.reverse()
    assert not set(comps) & {a, b, *route}
    stocks0 = {x: (VAC if loads[x] == 0 else UP) for x in range(80)}
    stocks0[a], stocks0[b] = DBL, VAC
    extra = {}
    if comp_form == "three colours":
        for c in comps:
            stocks0[c] = COLOUR
    else:                                   # one supplied +e reference at the first compensator owner
        stocks0[comps[0]] = VAC
        extra[comps[0]] = 3
    charge0 = {x: CHARGE_THIRDS[stocks0[x]] + extra.get(x, 0) for x in range(80)}
    joint = {}
    residual_count = 0
    for term in repair_terms(DBL, VAC, 0):
        field = calibrated(nbr, edges, charge0, a) if calibrate else ElectricField(edges)
        stocks = dict(stocks0)
        prior = field.read(a, b)
        field._put(a, b, prior + gain * (term.flux - term.prior_flux))
        stocks[a], stocks[b] = term.left, term.right
        ends = (show(F(field.enclosed([a]), 3)), show(F(field.enclosed([b]), 3)))
        for x, y in zip(route, route[1:]):
            sw = swap_term(stocks[x], stocks[y], field.read(x, y))
            field._put(x, y, field.read(x, y) + gain * (sw.flux - sw.prior_flux))
            stocks[x], stocks[y] = sw.left, sw.right
        rec = (show(F(field.enclosed([a, b]), 3)), show(F(field.enclosed([stop]), 3)))
        div = field.divergence()
        residual_count += sum(div.get(x, 0) != CHARGE_THIRDS[stocks[x]] + extra.get(x, 0) for x in range(80))
        key = f"ends {ends} receivers {rec}"
        joint[key] = show(F(joint.get(key, "0")) + abs(term.amplitude) ** 2)
    return {"compensators": comps, "form": comp_form, "calibrated": calibrate, "gain": show(gain),
            "joint_readings": joint, "owner_gauss_residuals_summed_over_terms": residual_count}


def main():
    cli = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    cli.add_argument("--archive", required=True, help="observations folder of the release")
    nbr, edges, loads, births, digests = sphere_parts(cli.parse_args().archive)
    result = {"schema": "reciprocal-seam.choice-ledgers.ledger-row01.v1", "release": RELEASE, "seed": SEED,
              "level1_manifest_sha256": MANIFEST_SHA, "input_sha256": digests, "dated_sources": DATED_SOURCES,
              "port_charges_sixths": list(PORT_CHARGES), "charge_thirds": list(CHARGE_THIRDS)}
    a, b = births[0]
    l1 = []
    for c in (F(0), F(1, 2), F(1), F(-1, 3)):          # c in e on every owner
        totals = component_totals(nbr, {x: 3 * c for x in range(80)})
        l1.append({"c_e_per_owner": show(c), "components_size_and_blank_total_thirds":
                   [(n, show(tot)) for n, tot in totals],
                   "gauss_solvable_without_compensating_reference": all(tot == 0 for _, tot in totals),
                   "strict_term_flux_changes_thirds": sorted({show(t.flux - t.prior_flux) for t in repair_terms(DBL, VAC, 0)}),
                   "one_owner_cut_after_birth_e_if_calibrated_on_an_open_aperture":
                   [show(F(CHARGE_THIRDS[UP], 3) + c), show(F(CHARGE_THIRDS[DOWN], 3) + c)]})
    result["L1_neutral_reference"] = l1

    l2 = []
    for name, s, alpha, t in (("specification (0,1,1,1,0,-3,-3)", 1, 1, 0), ("unit doubled", 2, 1, 0),
                              ("weak labels exchanged", 1, -1, 0), ("load shift t = 3 (one e per load)", 1, 1, 3),
                              ("Q = Y (alpha = 0)", 1, 0, 0), ("load shift t = 3/2 (half e per load)", 1, 1, F(3, 2)),
                              ("alpha = 3", 1, 3, 0)):
        tab = table(s, alpha, t)
        l2.append({"name": name, "scale": show(s), "alpha": alpha, "t_thirds_per_load": show(t),
                   "table_thirds": [show(x) for x in tab], "one_cell_birth_gain_1": one_cell_birth(tab)})
    result["L2_charge_tables"] = l2

    dist_all, _ = bfs(nbr, a)
    dstop, par = bfs(nbr, a, avoid={b})
    stop = min(x for x, d in dstop.items() if d == 3)
    route = [stop]
    while route[-1] != a:
        route.append(par[route[-1]])
    blocked = {a, b, *route, *nbr[a], *nbr[b], *nbr[stop]}
    pool = [x for x in dist_all if x not in blocked]
    farthest = sorted(pool, key=lambda x: (-dist_all[x], x))[:3]
    nearest = sorted(pool, key=lambda x: (dist_all[x], x))[:3]
    largest_keys = sorted(pool, reverse=True)[:3]
    l3 = []
    for g in (F(1), F(1, 2), F(0), F(2)):
        for comps in (farthest, nearest, largest_keys):
            l3.append(sphere_run(nbr, edges, loads, (a, b), comps, gain=g))
        l3.append(sphere_run(nbr, edges, loads, (a, b), farthest, gain=g, comp_form="one supplied +e"))
    l3.append(sphere_run(nbr, edges, loads, (a, b), farthest, gain=F(1), calibrate=False))
    result["L3_balanced_preparation"] = {"birth": [a, b], "route": list(reversed(route)), "runs": l3}
    (HERE / "ledger-row01.json").write_text(json.dumps(result, indent=1, default=str) + "\n")

    print("L1 neutral reference")
    for row in l1:
        print("  c =", row["c_e_per_owner"], "solvable:", row["gauss_solvable_without_compensating_reference"],
              "components:", row["components_size_and_blank_total_thirds"],
              "| one-owner cuts on an open aperture:", row["one_owner_cut_after_birth_e_if_calibrated_on_an_open_aperture"])
    print("L2 charge tables (one cell, gain 1)")
    for row in l2:
        print(f"  {row['name']}: table {row['table_thirds']} endpoints {row['one_cell_birth_gain_1']['endpoint_joint']}")
    print("L3 balanced preparation, birth", (a, b))
    for row in l3:
        print(f"  g={row['gain']} comps {row['compensators']} {row['form']} calibrated={row['calibrated']}: "
              f"{row['joint_readings']} residual-owner-count {row['owner_gauss_residuals_summed_over_terms']}")


if __name__ == "__main__":
    main()
