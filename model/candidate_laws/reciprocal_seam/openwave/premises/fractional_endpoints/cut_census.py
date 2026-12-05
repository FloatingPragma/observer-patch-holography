"""Nested closed cuts around every strict birth on the complete Level 2 and Level 3 spheres (first method).

Run from the RER root:
    OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -B \
        model/candidate_laws/reciprocal_seam/openwave/premises/fractional_endpoints/cut_census.py --archive ARCHIVE

ARCHIVE is the `observations` folder of release 20261203-electric-seams-v1 (see RUNS.md). The script reads the
archived primary rows and the archived sharp electric cohort (shot 0) from the run files in RER, checks them against
the run manifests of the archive, regenerates Level 2 with the registered kernel (shots 0 and 1), and reads every
nested closed cut around every strict birth under the registered archive reference R0 (change since preparation)
and the declared balanced opening rule R1 (minimum-norm D E = rho with one compensating charge at the smallest
owner of each component whose total is nonzero; held references uncharged). It also runs the two summation
controls: (a) fractional dressing of a colour-free background and (b) a planted +e/3 and -e/3 pair.
Writes cut-census.json beside this file.
"""
import argparse
import hashlib
import json
import os
import sys
from collections import Counter, deque
from pathlib import Path

import numpy as np

ROOT = Path(os.environ.get("RER_ROOT") or Path(__file__).resolve().parents[6])
sys.path.insert(0, str(ROOT))

LAW = ROOT / "model/candidate_laws/reciprocal_seam"
OUT = Path(__file__).resolve().parent / "cut-census.json"
RELEASE = "20261203-electric-seams-v1"
SEED = 2026120113
ABSENT = -128


def sha(b):
    return hashlib.sha256(b).hexdigest()


def load_level(archive, level):
    """Run file of RER, checked against the run manifest of the archive and the RER run manifest."""
    name = f"level{level}-seed{SEED}.npz"
    local = LAW / "runs" / name
    manifest_bytes = (archive / f"level{level}" / "manifest.json").read_bytes()
    files = json.loads(manifest_bytes)["files"]
    assert sha(local.read_bytes()) == files[f"level{level}/{name}"]["sha256"], "run file differs from run manifest"
    with np.load(local, allow_pickle=False) as z:
        arr = {k: z[k] for k in z.files}
    assert sha(np.ascontiguousarray(arr["primary_rows"]).tobytes()) == files[f"level{level}/material/rows.u8"]["sha256"]
    assert sha(np.ascontiguousarray(arr["electric"]).tobytes()) == files[f"level{level}/material/electric.i8"]["sha256"]
    runs = json.loads((LAW / "runs/manifest.json").read_text())["runs"]
    run = next(r for r in runs if r["level"] == level and r["seed"] == SEED)
    assert sha(np.ascontiguousarray(arr["primary_rows"]).tobytes()) == run["primary_rows_sha256"]
    return arr, {"run_manifest": f"observations/level{level}/manifest.json",
                 "run_manifest_sha256": sha(manifest_bytes),
                 "run_file": f"runs/{name}",
                 "run_file_sha256": files[f"level{level}/{name}"]["sha256"],
                 "rows_u8_sha256": files[f"level{level}/material/rows.u8"]["sha256"],
                 "electric_i8_sha256": files[f"level{level}/material/electric.i8"]["sha256"]}


def regenerate_level2(arr):
    """Registered kernel (coupled_run.cpp, electric_run.cpp) prepared again from the seed; compared byte for byte."""
    from model.candidate_laws.reciprocal_seam.coupled.native import prepared_sphere
    out = {shot: prepared_sphere(2, SEED, electric_shot=shot) for shot in (0, 1)}
    return {"rows_equal_archive": bool(np.array_equal(out[0].rows, arr["primary_rows"])),
            "electric_shot0_equal_archive": bool(np.array_equal(out[0].electric, arr["electric"])),
            "electric_shot1_sha256": sha(np.ascontiguousarray(out[1].electric).tobytes())}, out[1].electric


def structure(arr):
    g, rev, rows, el = (arr["neighbors"].astype(np.int64), arr["reverse"].astype(np.int64), arr["primary_rows"],
                        arr["electric"].astype(np.int64))
    n = len(rows)
    seams = []  # (a, s, b, t, status) with a < b, enrolled only
    for a in range(n):
        for s in range(3):
            b, t = int(g[a, s]), int(rev[a, s])
            status = int(rows[a, 4 + s]) >> 4
            assert (int(rows[b, 4 + t]) >> 4) == status
            if a < b and status != 3:
                assert el[a, s] != ABSENT and el[b, t] == -el[a, s]
                seams.append((a, s, b, t, status))
    return n, seams


def components(n, seams):
    adj = [[] for _ in range(n)]
    for a, s, b, t, st in seams:
        adj[a].append(b)
        adj[b].append(a)
    comp, comps = [-1] * n, []
    for v in range(n):
        if comp[v] >= 0:
            continue
        comp[v] = len(comps)
        members, q = [v], deque([v])
        while q:
            x = q.popleft()
            for y in adj[x]:
                if comp[y] < 0:
                    comp[y] = comp[v]
                    members.append(y)
                    q.append(y)
        comps.append(sorted(members))
    return adj, comp, comps


def min_norm_field(n, seams, comps, rho):
    """Minimum-norm seam flux with D E = rho on each component (a graph gradient); E[k] is outward from a."""
    E = np.zeros(len(seams))
    for members in comps:
        if len(members) < 2:
            continue
        pos = {v: i for i, v in enumerate(members)}
        L = np.zeros((len(members), len(members)))
        for a, s, b, t, st in seams:
            if a in pos:
                i, j = pos[a], pos[b]
                L[i, i] += 1; L[j, j] += 1; L[i, j] -= 1; L[j, i] -= 1
        rhs = np.array([float(rho[v]) for v in members])
        assert abs(rhs.sum()) < 1e-9, "component not balanced"
        phi = np.linalg.lstsq(L, rhs, rcond=None)[0]
        for k, (a, s, b, t, st) in enumerate(seams):
            if a in pos:
                E[k] = phi[pos[a]] - phi[pos[b]]
    return E


def divergence(n, seams, E):
    d = np.zeros(n)
    for k, (a, s, b, t, st) in enumerate(seams):
        d[a] += E[k]
        d[b] -= E[k]
    return d


def cut_reading(inside, seams, E):
    """Sum of the outward seam readings of the owners inside the cut, in e/3."""
    total = 0
    for k, (a, s, b, t, st) in enumerate(seams):
        ia, ib = a in inside, b in inside
        if ia and not ib:
            total += E[k]
        elif ib and not ia:
            total -= E[k]
    return total


def boundary_count(inside, seams):
    return sum((a in inside) != (b in inside) for a, s, b, t, st in seams)


def nested(centre, adj, comp_members):
    ball, frontier = set(centre), set(centre)
    layers = [frozenset(ball)]
    while len(ball) < len(comp_members):
        nxt = {y for x in frontier for y in adj[x] if y not in ball}
        if not nxt:
            break
        ball |= nxt
        frontier = nxt
        layers.append(frozenset(ball))
    return layers


def census(arr, el=None, tag="archive shot 0"):
    n, seams = structure(arr)
    el = arr["electric"].astype(np.int64) if el is None else el.astype(np.int64)
    rows = arr["primary_rows"]
    rho0, rho1 = el[:, 5].copy(), el[:, 6].copy()
    loads0, loads1 = rows[:, 0].astype(int), rows[:, 1].astype(int)
    prep = Counter((int(loads0[v]), int(rho0[v])) for v in range(n))
    settled = Counter((int(loads1[v]), int(rho1[v])) for v in range(n))
    adj, comp, comps = components(n, seams)
    strict = [(a, b) for a, s, b, t, st in seams if st == 1]
    # R0: archived primary change on every enrolled seam, outward from a
    delta = np.array([float(el[a, s]) for a, s, b, t, st in seams])
    assert np.allclose(divergence(n, seams, delta), rho1 - rho0), "archive Gauss residual"
    # R1: one compensating charge at the smallest owner of each component with a nonzero total
    ext = np.zeros(n, dtype=np.int64)
    comp_totals, compensating = [], []
    for members in comps:
        if len(members) < 2:
            continue
        Q = int(sum(rho0[v] for v in members))
        comp_totals.append({"owners": len(members), "total_charge_thirds": Q})
        if Q:
            ext[members[0]] = -Q
            compensating.append({"owner": int(members[0]), "charge_thirds": -Q})
    E0 = min_norm_field(n, seams, comps, rho0 + ext)
    cut_owners = np.array([len(adj[v]) > 0 for v in range(n)])
    assert np.allclose(divergence(n, seams, E0)[cut_owners], (rho0 + ext)[cut_owners])
    E1 = E0 + delta
    assert np.allclose(divergence(n, seams, E1)[cut_owners], (rho1 + ext)[cut_owners])
    refs = {v for v in range(n) if ext[v]}
    st = {"all": Counter(), "no_ref": Counter(), "ref": Counter(), "centre": Counter(), "end": Counter()}
    r0_whole = changed = 0
    canon, families = [], []
    for (a, b) in strict:
        members = comps[comp[a]]
        for fam, centre in (("pair", (a, b)), ("end_a", (a,)), ("end_b", (b,))):
            seq = []
            for r, ball in enumerate(nested(centre, adj, members)):
                if boundary_count(ball, seams) == 0:
                    continue
                read1 = cut_reading(ball, seams, E1)
                read0 = cut_reading(ball, seams, delta)
                gauss1 = int(sum(rho1[v] + ext[v] for v in ball))
                gauss0 = int(sum(rho0[v] + ext[v] for v in ball))
                assert abs(read1 - gauss1) < 1e-7 and round(read0) == int(sum(rho1[v] - rho0[v] for v in ball))
                c, hasref = gauss1 % 3, bool(ball & refs)
                if fam == "pair":
                    st["all"][c] += 1
                    st["ref" if hasref else "no_ref"][c] += 1
                    r0_whole += int(round(read0) % 3 == 0)
                    changed += int(gauss1 % 3 != gauss0 % 3)
                    if r == 0:
                        st["centre"][c] += 1
                    canon.append(f"{a},{b},{r},{gauss1},{int(round(read0))};")
                elif r == 0:
                    st["end"][c] += 1
                seq.append((c, hasref))
            if fam == "pair":
                families.append(seq)
    # Native fractional endpoint: centre cut of nonzero class that does not hold a compensating charge
    native_endpoints = sum(1 for seq in families if seq and seq[0][0] != 0 and not seq[0][1])
    centre_on_ref = sum(1 for seq in families if seq and seq[0][1])
    single = Counter(int(rho1[v] + ext[v]) % 3 for v in range(n) if adj[v])
    srt = lambda c: {str(k): c[k] for k in sorted(c)}
    return {
        "source": tag, "owners": n, "enrolled_seams": len(seams), "strict_births": len(strict),
        "components_with_seams": comp_totals,
        "owners_without_enrolled_seam": len([c for c in comps if len(c) == 1]),
        "preparation_load_charge_counts": {f"load{k[0]}_q{k[1]}": v for k, v in sorted(prep.items())},
        "settled_load_charge_counts": {f"load{k[0]}_q{k[1]}": v for k, v in sorted(settled.items())},
        "load_one_homes": int(sum(loads0 == 1)),
        "colour_read_outcomes": int(sum(rho0 == 1)),
        "owners_whose_charge_changed_mod3": int(sum((rho1[v] - rho0[v]) % 3 != 0 for v in range(n))),
        "strict_endpoint_charges_settled": srt(Counter(int(rho1[x]) for p in strict for x in p)),
        "nested_pair_cuts": len(canon),
        "cuts_whose_class_changed_under_primary_repair": changed,
        "R0_whole_unit_cuts": r0_whole,
        "R1_compensating_charges": compensating,
        "R1_opening_field_seams_non_integer": int(sum(abs(x - round(x)) > 1e-9 for x in E0)),
        "R1_class_mod3_all": srt(st["all"]),
        "R1_class_mod3_not_enclosing_compensating_charge": srt(st["no_ref"]),
        "R1_class_mod3_enclosing_compensating_charge": srt(st["ref"]),
        "R1_centre_cut_class_pair": srt(st["centre"]),
        "R1_centre_cut_class_single_endpoint": srt(st["end"]),
        "R1_births_whose_centre_cut_holds_the_compensating_charge": centre_on_ref,
        "R1_native_fractional_endpoints": native_endpoints,
        "R1_one_owner_cuts_class_mod3": srt(single),
        "cuts_digest": sha("".join(canon).encode()),
        "cuts_digest_format": "sha256 of 'a,b,r,R1 reading,R0 reading;' per nested pair cut, in birth and ring order",
    }, (n, seams, adj, comp, comps, rho1)


def controls(ctx):
    """(a) fractional dressing and (b) planted pair, both on the colour-free background (float field, exact Gauss)."""
    n, seams, adj, comp, comps, rho1 = ctx
    giant = max(comps, key=len)
    rho_cf = np.where(rho1 == 1, 0, rho1)  # every colour reading set to zero charge
    ext_cf = np.zeros(n, dtype=np.int64)
    for members in comps:
        if len(members) > 1:
            Q = int(sum(rho_cf[v] for v in members))
            if Q:
                ext_cf[members[0]] = -Q
    E = min_norm_field(n, seams, comps, rho_cf + ext_cf)
    nonint = int(sum(abs(x - round(x)) > 1e-9 for x in E))
    # divergence-free dressing: rational circulation on every fundamental cycle of a BFS tree of the giant component
    rng = np.random.default_rng(7)
    parent = {giant[0]: None}
    q = deque([giant[0]])
    while q:
        x = q.popleft()
        for y in adj[x]:
            if y not in parent:
                parent[y] = x
                q.append(y)

    def to_root(v):
        p = [v]
        while parent[p[-1]] is not None:
            p.append(parent[p[-1]])
        return p

    idx = {(a, b): k for k, (a, s, b, t, st) in enumerate(seams)}
    dressed = E.copy()

    def push(u, w, x):
        if (u, w) in idx:
            dressed[idx[(u, w)]] += x
        else:
            dressed[idx[(w, u)]] -= x

    chords = 0
    for a, s, b, t, st in seams:
        if comp[a] != comp[giant[0]] or parent.get(a) == b or parent.get(b) == a:
            continue
        amp = rng.integers(1, 26) / 27.0
        chords += 1
        push(a, b, amp)
        pb, pa = to_root(b), to_root(a)
        for u, w in zip(pb, pb[1:]):
            push(u, w, amp)
        for u, w in zip(pa, pa[1:]):
            push(u, w, -amp)
    mask = np.array([len(adj[v]) > 0 for v in range(n)])
    assert np.allclose(divergence(n, seams, dressed)[mask], (rho_cf + ext_cf)[mask])
    whole = total = 0
    for members in comps:
        if len(members) < 2:
            continue
        for centre in members[:: max(1, len(members) // 40)]:
            for ball in nested((centre,), adj, members):
                if boundary_count(ball, seams) == 0:
                    continue
                x = cut_reading(ball, seams, dressed)
                total += 1
                whole += int(abs(x - 3 * round(x / 3)) < 1e-7)
    ctrl_a = {"background": "settled charges with every colour reading set to zero",
              "opening_field_seams_non_integer": nonint, "seams": len(seams),
              "divergence_free_cycle_dressings": chords, "nested_cuts_read": total, "nested_cuts_whole_units": whole}
    # (b) planted +1 at p, -1 at the smallest owner two enrolled hops away
    p = giant[len(giant) // 2]
    dist, q = {p: 0}, deque([p])
    while q:
        x = q.popleft()
        for y in adj[x]:
            if y not in dist:
                dist[y] = dist[x] + 1
                q.append(y)
    partner = min(v for v, d in dist.items() if d == 2)
    rho_pl = (rho_cf + ext_cf).copy()
    rho_pl[p] += 1
    rho_pl[partner] -= 1
    Ep = min_norm_field(n, seams, comps, rho_pl)
    seqs = {}
    for name, centre in (("endpoint", p), ("partner", partner)):
        seqs[name] = [int(round(cut_reading(ball, seams, Ep))) % 3 for ball in nested((centre,), adj, giant)
                      if boundary_count(ball, seams)][:8]
    fractional = [int(v) for v in giant if int(round(cut_reading({v}, seams, Ep))) % 3 != 0]
    ctrl_b = {"planted_endpoint": int(p), "planted_partner": int(partner),
              "class_sequence_around_endpoint": seqs["endpoint"], "class_sequence_around_partner": seqs["partner"],
              "owners_whose_one_owner_cut_is_fractional": fractional}
    return ctrl_a, ctrl_b


def main():
    cli = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    cli.add_argument("--archive", type=Path, required=True, help="observations folder of the release")
    args = cli.parse_args()
    report = {"release": RELEASE, "seed": SEED, "electric_shot": 0, "levels": {}}
    for level in (2, 3):
        arr, prov = load_level(args.archive, level)
        entry = {"inputs": prov}
        if level == 2:
            entry["registered_regeneration"], el_shot1 = regenerate_level2(arr)
        res, ctx = census(arr)
        entry["census_shot0"] = res
        entry["control_a_dressing"], entry["control_b_planted_pair"] = controls(ctx)
        if level == 2:
            entry["census_shot1_registered_regeneration"] = census(arr, el_shot1, tag="registered regeneration shot 1")[0]
        report["levels"][str(level)] = entry
    OUT.write_text(json.dumps(report, indent=1) + "\n")
    for level, entry in report["levels"].items():
        c = entry["census_shot0"]
        print(f"Level {level}: {c['nested_pair_cuts']} cuts, {c['cuts_whose_class_changed_under_primary_repair']} class "
              f"changes, R0 whole {c['R0_whole_unit_cuts']}, R1 classes {c['R1_class_mod3_all']}, "
              f"native endpoints {c['R1_native_fractional_endpoints']}")


if __name__ == "__main__":
    main()
