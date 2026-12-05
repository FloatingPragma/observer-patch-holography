"""Exact recount of the nested-cut census from the raw release files, sharing no code with cut_census.py.

Run from the RER root:
    python3 -B model/candidate_laws/reciprocal_seam/openwave/premises/fractional_endpoints/exact_recount.py \
        --archive ARCHIVE

ARCHIVE is the `observations` folder of release 20261203-electric-seams-v1 (see RUNS.md). The script reads the raw
files rows.u8, neighbors.u32, reverse.u8 and electric.i8 of the complete Level 2 and Level 3 spheres, checks them
against the run manifests, rebuilds the electric cohort from the hash draws of coupled/electric_run.cpp (written here
from the C++ text), builds its own nested layers, and reads every cut in exact rationals on a depth-first tree field
rooted at the largest owner with random rational cycle dressings. It reports:
  - the census under six opening rules: the declared R1 (compensating charge at the smallest owner), three other
    placements of that charge, the registered archive reference R0, and R1 with each held reference carrying the
    conjugate colour class;
  - the class-change census over electric shots 0 to 63, with the class of the giant component and of the sphere;
  - a dynamic control: one booked full exchange of a colour stock with an enrolled neighbour across a cut boundary.
Writes exact-recount.json beside this file.
"""
import argparse
import hashlib
import json
import random
import struct
from collections import Counter
from fractions import Fraction
from pathlib import Path

OUT = Path(__file__).resolve().parent / "exact-recount.json"
RELEASE = "20261203-electric-seams-v1"
SEED = 2026120113
CH = [0, 1, 1, 1, 0, -3, -3]  # SPEC.md "Electric seams": vacuum, three colours, upper weak, lower weak, double
EXT = 0xFFFFFFFF
ABSENT = -128
RAW = ("rows.u8", "neighbors.u32", "reverse.u8", "electric.i8")


def h(domain, seed, shot, a, b):
    return hashlib.sha256(domain + b"\0" + struct.pack("<4Q", seed, shot, a, b)).digest()[0]


def colour_draw(shot, key):
    t = 0
    while True:
        byte = h(b"reciprocal-seam-electric-stock", SEED, shot, key, t)
        if byte < 255:
            return CH[1 + byte % 5]
        t += 1


def load(archive, level):
    manifest = (archive / f"level{level}" / "manifest.json").read_bytes()
    files = json.loads(manifest)["files"]
    raw, digests = {}, {"run_manifest_sha256": hashlib.sha256(manifest).hexdigest()}
    for name in RAW:
        raw[name] = (archive / f"level{level}" / "material" / name).read_bytes()
        digest = hashlib.sha256(raw[name]).hexdigest()
        assert digest == files[f"level{level}/material/{name}"]["sha256"], f"{name} differs from the run manifest"
        digests[name.replace(".", "_") + "_sha256"] = digest
    rows, nb, rv, el = (raw[k] for k in RAW)
    n = len(rows) // 48
    R = [rows[48 * i:48 * i + 48] for i in range(n)]
    N = [struct.unpack_from("<3I", nb, 12 * i) for i in range(n)]
    V = [tuple(rv[3 * i:3 * i + 3]) for i in range(n)]
    E = [struct.unpack_from("<8b", el, 8 * i) for i in range(n)]
    return n, R, N, V, E, digests


def cohort(n, R, N, V, shot):
    """electric.i8 for one shot, rebuilt from the C++ text of coupled/electric_run.cpp."""
    out = [[ABSENT] * 8 for _ in range(n)]
    for o in range(n):
        load0 = R[o][0]
        out[o][5] = colour_draw(shot, o) if load0 == 1 else (CH[6] if load0 == 2 else CH[0])
        out[o][6] = out[o][5]
        for s in range(3):
            p = N[o][s]
            if p == EXT:
                continue
            rec = R[o][4 + s]
            st, left = rec >> 4, rec & 3
            if st == 3:
                continue
            if st == 0:
                out[o][s] = 0
                continue
            a, b = o, p
            outcome = (h(b"reciprocal-seam-electric", SEED, shot, min(a, b), max(a, b)) & 1) ^ (1 if a > b else 0)
            before = CH[6 if left == 2 else 0]
            after = CH[4 if outcome else 5]
            out[o][s] = after - before
            out[o][6] = after
    for o in range(n):
        if R[o][22] != 1:
            continue
        s = R[o][23]
        p, t = N[o][s], V[o][s]
        tr = out[p][6] - out[o][6]
        out[o][3] = out[o][s] + tr
        out[p][3] = out[p][t] - tr
        out[o][4] = out[o][3] - tr
        out[p][4] = out[p][3] + tr
        out[o][7] = s
        out[p][7] = t
    return out


def sha_cohort(c):
    return hashlib.sha256(b"".join(struct.pack("<8b", *r) for r in c)).hexdigest()


def graph(n, R, N, V):
    seams, adj = [], [[] for _ in range(n)]
    for o in range(n):
        for s in range(3):
            p = N[o][s]
            if p == EXT or o > p:
                continue
            st = R[o][4 + s] >> 4
            if st != 3:
                seams.append((o, s, p, V[o][s], st))
                adj[o].append(p)
                adj[p].append(o)
    comp, comps = [-1] * n, []
    for v in range(n):
        if comp[v] >= 0:
            continue
        stack, mem = [v], []
        comp[v] = len(comps)
        while stack:
            x = stack.pop()
            mem.append(x)
            for y in adj[x]:
                if comp[y] < 0:
                    comp[y] = comp[v]
                    stack.append(y)
        comps.append(sorted(mem))
    return seams, adj, comp, comps


def layers(centre, adj, size):
    ball, out, front = set(centre), [frozenset(centre)], list(centre)
    while len(ball) < size:
        nxt = []
        for x in front:
            for y in adj[x]:
                if y not in ball:
                    ball.add(y)
                    nxt.append(y)
        if not nxt:
            break
        front = nxt
        out.append(frozenset(ball))
    return out


def bfs_path(adj, src, dst, banned):
    prev, q = {src: None}, [src]
    for x in q:
        if x == dst:
            break
        for y in adj[x]:
            if {x, y} == set(banned):
                continue
            if y not in prev:
                prev[y] = x
                q.append(y)
    if dst not in prev:
        return None
    path = [dst]
    while prev[path[-1]] is not None:
        path.append(prev[path[-1]])
    return path[::-1]


def tree_field(seams, adj, comps, rho, rng):
    """Exact field with divergence rho: depth-first tree rooted at the largest owner, random rational cycle dressing."""
    F = {}
    for m in comps:
        if len(m) < 2:
            continue
        root = m[-1]
        parent, order, stack, seen = {root: None}, [], [root], {root}
        while stack:
            x = stack.pop()
            order.append(x)
            for y in adj[x]:
                if y not in seen:
                    seen.add(y)
                    parent[y] = x
                    stack.append(y)
        sub = {v: Fraction(rho[v]) for v in m}
        for v in reversed(order[1:]):
            p = parent[v]
            F[(v, p)] = sub[v]  # outward from v toward its parent
            sub[p] += sub[v]
        assert sub[root] == 0
    E = {(a, b): F.get((a, b), Fraction(0)) - F.get((b, a), Fraction(0)) for a, s, b, t, st in seams}
    for a, s, b, t, st in seams:
        if rng.random() < 0.3:
            path = bfs_path(adj, b, a, banned=(a, b))
            if path is None:
                continue
            x = Fraction(rng.randint(1, 26), 27)
            E[(a, b)] += x
            for u, w in zip(path, path[1:]):
                if (u, w) in E:
                    E[(u, w)] += x
                else:
                    E[(w, u)] -= x
    return E


def read_cut(ball, seams, E):
    tot = Fraction(0)
    for a, s, b, t, st in seams:
        ia, ib = a in ball, b in ball
        if ia and not ib:
            tot += E[(a, b)]
        elif ib and not ia:
            tot -= E[(a, b)]
    return tot


def boundary(ball, seams):
    return sum((a in ball) != (b in ball) for a, s, b, t, st in seams)


def census(n, seams, adj, comp, comps, q0, q1, ext, field_check=False):
    births = [(a, b) for a, s, b, t, st in seams if st == 1]
    refs = {v for v in range(n) if ext[v]}
    hist_all, hist_noref, hist_ref, centre = Counter(), Counter(), Counter(), Counter()
    changed = ncuts = centre_ref = mism = 0
    fams = []
    if field_check:
        E1 = tree_field(seams, adj, comps, [q0[v] + ext[v] for v in range(n)], random.Random(11))
        for a, s, b, t, st in seams:
            if st == 1:
                E1[(a, b)] += q1[a] - q0[a]  # primary strict change, outward from a
    for a, b in births:
        seq = []
        for r, ball in enumerate(layers((a, b), adj, len(comps[comp[a]]))):
            if not boundary(ball, seams):
                continue
            ncuts += 1
            s0 = sum(q0[v] + ext[v] for v in ball)
            s1 = sum(q1[v] + ext[v] for v in ball)
            if field_check:
                mism += int(read_cut(ball, seams, E1) != s1)
            c, hasref = s1 % 3, bool(ball & refs)
            hist_all[c] += 1
            (hist_ref if hasref else hist_noref)[c] += 1
            changed += int((s1 - s0) % 3 != 0)
            if r == 0:
                centre[c] += 1
                centre_ref += int(hasref)
            seq.append((c, hasref))
        fams.append(seq)
    srt = lambda c: {str(k): c[k] for k in sorted(c)}
    out = {"cuts": ncuts, "cuts_with_nonzero_class": hist_all[1] + hist_all[2],
           "class_all": srt(hist_all), "class_not_enclosing_compensating_charge": srt(hist_noref),
           "class_enclosing_compensating_charge": srt(hist_ref), "class_changed": changed,
           "centre_class": srt(centre), "centre_holding_compensating_charge": centre_ref,
           "native_fractional_endpoints": sum(1 for s in fams if s and s[0][0] != 0 and not s[0][1]),
           "one_owner_class": srt(Counter((q1[v] + ext[v]) % 3 for v in range(n) if adj[v]))}
    if field_check:
        out["exact_field_reading_minus_gauss_mismatches"] = mism
    return out


def ext_at(comps, q, pick):
    ext = [0] * len(q)
    for m in comps:
        if len(m) < 2:
            continue
        Q = sum(q[v] for v in m)
        if Q:
            ext[pick(m)] = -Q
    return ext


def level_report(archive, level):
    n, R, N, V, Earch, digests = load(archive, level)
    rec = {"inputs": digests}
    c0 = cohort(n, R, N, V, 0)
    rec["rebuilt_shot0_equals_archive"] = [tuple(r) for r in c0] == [tuple(r) for r in Earch]
    if level == 2:
        rec["rebuilt_shot1_sha256"] = sha_cohort(cohort(n, R, N, V, 1))
    seams, adj, comp, comps = graph(n, R, N, V)
    q0 = [Earch[v][5] for v in range(n)]
    q1 = [Earch[v][6] for v in range(n)]
    rec["owners"], rec["enrolled_seams"] = n, len(seams)
    rec["strict_births"] = sum(1 for x in seams if x[4] == 1)
    rec["component_owners_and_totals"] = [[len(m), sum(q0[v] for v in m)] for m in comps]
    rec["load_one_homes"] = sum(1 for v in range(n) if R[v][0] == 1)
    rec["colour_read_outcomes"] = sum(1 for v in range(n) if q0[v] == 1)
    rec["owners_whose_charge_changed_mod3"] = sum(1 for v in range(n) if (q1[v] - q0[v]) % 3)
    rules = {}
    rules["R1_declared_smallest_owner"] = census(n, seams, adj, comp, comps, q0, q1,
                                                 ext_at(comps, q0, lambda m: m[0]), field_check=True)
    rules["R1_largest_owner"] = census(n, seams, adj, comp, comps, q0, q1, ext_at(comps, q0, lambda m: m[-1]))
    rng = random.Random(5)
    rules["R1_random_owner"] = census(n, seams, adj, comp, comps, q0, q1, ext_at(comps, q0, lambda m: rng.choice(m)))
    ends = {x for a, s, b, t, st in seams if st == 1 for x in (a, b)}
    dist, queue = {v: 0 for v in ends}, list(ends)
    for x in queue:
        for y in adj[x]:
            if y not in dist:
                dist[y] = dist[x] + 1
                queue.append(y)
    rules["R1_farthest_from_births"] = census(n, seams, adj, comp, comps, q0, q1,
                                              ext_at(comps, q0, lambda m: max(m, key=lambda v: (dist.get(v, -1), -v))))
    zero, dq = [0] * n, [q1[v] - q0[v] for v in range(n)]
    rules["R0_registered_archive_reference"] = census(n, seams, adj, comp, comps, zero, dq,
                                                      ext_at(comps, zero, lambda m: m[0]))
    # Alternative reading: each held reference carries the conjugate colour class at its owner
    qh0 = [q0[v] - (1 if q0[v] == 1 else 0) for v in range(n)]
    qh1 = [q1[v] - (1 if q0[v] == 1 else 0) for v in range(n)]
    rules["R1_held_reference_conjugate"] = census(n, seams, adj, comp, comps, qh0, qh1,
                                                  ext_at(comps, qh0, lambda m: m[0]))
    rec["opening_rules"] = rules
    # Shots 0 to 63: class change per cut, class of the giant component and of the whole sphere
    giant = max(comps, key=len)
    births = [(a, b) for a, s, b, t, st in seams if st == 1]
    cutlists = []
    for a, b in births:
        prev = set()
        for ball in layers((a, b), adj, len(comps[comp[a]])):
            cutlists.append((list(ball - prev), bool(boundary(ball, seams))))
            prev = set(ball)
        cutlists.append(None)
    tot_cuts = tot_changed = 0
    giant_cls, sphere_cls, colours = Counter(), Counter(), []
    for shot in range(64):
        c = cohort(n, R, N, V, shot) if shot else c0
        dq_s = [c[v][6] - c[v][5] for v in range(n)]
        run = 0
        for item in cutlists:
            if item is None:
                run = 0
                continue
            added, isb = item
            run += sum(dq_s[v] for v in added)
            if isb:
                tot_cuts += 1
                tot_changed += int(run % 3 != 0)
        a0 = [c[v][5] for v in range(n)]
        giant_cls[sum(a0[v] for v in giant) % 3] += 1
        sphere_cls[sum(a0) % 3] += 1
        colours.append(sum(1 for v in range(n) if a0[v] == 1))
    rec["shots_0_63"] = {"cuts": tot_cuts, "class_changed": tot_changed,
                         "giant_component_class_counts": {str(k): giant_cls[k] for k in sorted(giant_cls)},
                         "whole_sphere_class_counts": {str(k): sphere_cls[k] for k in sorted(sphere_cls)},
                         "colour_read_outcomes_min_max": [min(colours), max(colours)]}
    # Dynamic control: one booked full exchange (labels and charges swap) between a colour owner and an enrolled
    # neighbour of another class, on the first such seam that is a boundary seam of a nested cut around a birth
    planted = None
    for a, b in births:
        for ball in layers((a, b), adj, len(comps[comp[a]])):
            for x, s, y, t, st in seams:
                if (x in ball) != (y in ball) and ((q1[x] == 1) != (q1[y] == 1)) and (q1[x] - q1[y]) % 3:
                    planted = (x, y)
                    break
            if planted:
                break
        if planted:
            break
    x, y = planted
    q2 = list(q1)
    q2[x], q2[y] = q1[y], q1[x]
    ch = tot = 0
    for a, b in births:
        for ball in layers((a, b), adj, len(comps[comp[a]])):
            if not boundary(ball, seams):
                continue
            tot += 1
            ch += int(sum(q2[v] - q0[v] for v in ball) % 3 != 0)
    rec["control_booked_colour_exchange"] = {"seam": [x, y], "charges_before_thirds": [q1[x], q1[y]],
                                             "cuts": tot, "cuts_whose_class_changed": ch}
    return rec


def main():
    cli = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    cli.add_argument("--archive", type=Path, required=True, help="observations folder of the release")
    args = cli.parse_args()
    # Probability that the sharp read of a load-one home returns a colour level: bytes 0..254 give 1 + byte % 5
    colour = Fraction(sum(1 for byte in range(255) if CH[1 + byte % 5] == 1), 255)
    report = {"release": RELEASE, "seed": SEED, "sharp_read_colour_probability": str(colour),
              "levels": {str(level): level_report(args.archive, level) for level in (2, 3)}}
    OUT.write_text(json.dumps(report, indent=1) + "\n")
    for level, rec in report["levels"].items():
        rules = rec["opening_rules"]
        print(f"Level {level}: " + ", ".join(f"{k} {v['cuts_with_nonzero_class']}/{v['cuts']}" for k, v in rules.items())
              + f"; shots 0-63 class changes {rec['shots_0_63']['class_changed']}/{rec['shots_0_63']['cuts']}"
              + f"; booked exchange control {rec['control_booked_colour_exchange']['cuts_whose_class_changed']}")


if __name__ == "__main__":
    main()
