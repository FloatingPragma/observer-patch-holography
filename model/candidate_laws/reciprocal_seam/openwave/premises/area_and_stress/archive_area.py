"""Area test, method 2: the registered archive rows of the release, with Python integers and exact fractions.

From the RER root, after collider_area.mjs:

    python3 -B model/candidate_laws/reciprocal_seam/openwave/premises/area_and_stress/archive_area.py

Shares no code with method 1 (collider_area.mjs): enrollment, service ranks, home loads, births and first-receipt
versions are read from the archived rows of the complete Level 1 and Level 2 spheres (no Collider code, no ballot
code). Recomputes the birth probability of every enrolled seam (also by brute force over every home-load word of
each seam's predecessor-closed set with at most 13 owners), the region counts and the matched-volume comparisons,
and stops if any value differs from collider-area.json. Writes archive-area.json beside this file.
"""
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations
from pathlib import Path
import json
import os
import re
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
RER = Path(os.environ.get("RER_ROOT") or Path(__file__).resolve().parents[6])
RUNS = RER / "model/candidate_laws/reciprocal_seam/runs"
RELEASE, SEED = "20261203-electric-seams-v1", 2026120113
ODDS = (1, 5, 1)


def require(test, why):
    if not test:
        raise SystemExit("FAILED: " + why)


def file_sha(path):
    return sha256(Path(path).read_bytes()).hexdigest()


def compact(text):
    return re.sub(r"\[\s+([^\[\]{}]*?)\s+\]", lambda m: "[" + re.sub(r",\s+", ", ", m.group(1)) + "]", text)


def load(level):
    manifest = json.loads((RUNS / "manifest.json").read_text())
    require(manifest["release"] == RELEASE, "the run manifest names another release")
    run = next(r for r in manifest["runs"] if r["level"] == level)
    require(run["seed"] == SEED and file_sha(RUNS / run["archive"]) == run["archive_sha256"],
            "the archive differs from the run manifest")
    z = np.load(RUNS / run["archive"], allow_pickle=False)
    rows = z["primary_rows"]
    require(sha256(np.ascontiguousarray(rows, dtype=np.uint8)).hexdigest() == run["primary_rows_sha256"],
            "archive rows differ from the run manifest")
    return z["neighbors"].astype(int), z["reverse"].astype(int), rows.astype(int), z["first_receipts"].astype(int), run


def seams_of(nb, rev, rows):
    n = len(rows)
    seams, local = [], [[] for _ in range(n)]
    for a in range(n):
        for s in range(3):
            b, t = int(nb[a, s]), int(rev[a, s])
            if a >= b:
                continue
            word, back = rows[a, 4 + s], rows[b, 4 + t]
            decision = word >> 4
            mutual = (rows[a, 7] >> s) & 1 and (rows[b, 7] >> t) & 1
            depth = rows[a, 8 + 2 * s] + 256 * rows[a, 9 + 2 * s]
            require(depth == rows[b, 8 + 2 * t] + 256 * rows[b, 9 + 2 * t], "the two ends disagree on the rank")
            require(bool(mutual) == (decision != 3) == (depth > 0), "enrollment, decision and rank disagree")
            require((back >> 4) == decision and (word & 3) == ((back >> 2) & 3) and ((word >> 2) & 3) == (back & 3),
                    "the two ends disagree on the comparison word")
            if mutual:
                g = (a, b, int(depth), decision == 1)
                seams.append(g)
                local[a].append(g)
                local[b].append(g)
    for row in local:
        row.sort(key=lambda g: g[2])
        require(len({g[2] for g in row}) == len(row), "tied ranks at an owner")
    return seams, local


def closed_set(g, local, memo):
    """Seams served earlier at the two owners, recursively (the predecessor-closed set)."""
    if g in memo:
        return memo[g]
    out = {g}
    for x in g[:2]:
        for h in local[x]:
            if h[2] >= g[2]:
                break
            out |= closed_set(h, local, memo)
    memo[g] = out
    return out


def birth_probability(g, local, memo):
    """Exact, with a dictionary over the loads of the owners in play."""
    order = sorted(closed_set(g, local, memo), key=lambda h: h[2])
    require(order[-1] == g, "the seam is not last in its set")
    last = {}
    for i, h in enumerate(order):
        last[h[0]] = last[h[1]] = i
    states = {(): 1}
    seen, hit = set(), 0
    for i, h in enumerate(order):
        for x in h[:2]:
            if x not in seen:
                seen.add(x)
                grown = {}
                for key, w in states.items():
                    for v in range(3):
                        k = tuple(sorted(key + ((x, v),)))
                        grown[k] = grown.get(k, 0) + w * ODDS[v]
                states = grown
        a, b = h[0], h[1]
        moved = {}
        for key, w in states.items():
            d = dict(key)
            if {d[a], d[b]} == {0, 2}:
                d[a] = d[b] = 1
                if h == g:
                    hit += w
            for x in (a, b):
                if last[x] == i:
                    del d[x]
            k = tuple(sorted(d.items()))
            moved[k] = moved.get(k, 0) + w
        states = moved
    require(sum(states.values()) == 7 ** len(seen), "weights do not sum to one")
    return F(hit, 7 ** len(seen))


def brute(g, local, memo, limit=13):
    """Every home-load word of the set, vectorised. A different algorithm from birth_probability."""
    order = sorted(closed_set(g, local, memo), key=lambda h: h[2])
    owners = sorted({x for h in order for x in h[:2]})
    if len(owners) > limit:
        return None
    index = {x: i for i, x in enumerate(owners)}
    m = len(owners)
    codes = np.arange(3 ** m, dtype=np.int64)
    loads = np.empty((m, 3 ** m), dtype=np.int8)
    weight = np.ones(3 ** m, dtype=np.int64)
    for i in range(m):
        loads[i] = (codes // 3 ** i) % 3
        weight *= np.where(loads[i] == 1, 5, 1)
    hit = None
    for h in order:
        i, j = index[h[0]], index[h[1]]
        strict = (loads[i] + loads[j] == 2) & (loads[i] != loads[j])
        loads[i][strict] = 1
        loads[j][strict] = 1
        if h == g:
            hit = strict
    return F(int(weight[hit].sum()), 7 ** m)


def matching(rim):
    adj = {}
    for a, b in rim:
        adj.setdefault(a, []).append(b)
    match = {}

    def augment(a, seen):
        for b in adj[a]:
            if b in seen:
                continue
            seen.add(b)
            if b not in match or augment(match[b], seen):
                match[b] = a
                return True
        return False

    return sum(augment(a, set()) for a in adj)


def pairs(regions, S, A, key):
    groups = {}
    for r in regions:
        groups.setdefault(key(r), []).append(r)
    count, low, high, sxy, sxx = 0, None, None, F(0), 0
    for members in groups.values():
        for p, q in combinations(members, 2):
            dA = A(q) - A(p)
            if dA == 0:
                continue
            dS = S(q) - S(p)
            c = dS / dA
            count += 1
            low = c if low is None or c < low else low
            high = c if high is None or c > high else high
            sxy += dS * dA
            sxx += dA * dA
    if not count:
        return {"pairs": 0}
    return {"pairs": count, "least": str(low), "greatest": str(high), "pooled": str(sxy / sxx)}


def main():
    theirs_path = HERE / "collider-area.json"
    theirs = json.loads(theirs_path.read_text())
    require(theirs["release"] == RELEASE and theirs["seed"] == SEED, "collider-area.json is for another run")
    report = {"release": RELEASE, "seed": SEED, "generated_by": "archive_area.py",
              "inputs": {"run_manifest_sha256": file_sha(RUNS / "manifest.json"),
                         "collider_area_json_sha256": file_sha(theirs_path)},
              "levels": []}
    for level in (1, 2):
        nb, rev, rows, receipts, run = load(level)
        report["inputs"][f"level{level}_archive_sha256"] = run["archive_sha256"]
        report["inputs"][f"level{level}_primary_rows_sha256"] = run["primary_rows_sha256"]
        n = len(rows)
        seams, local = seams_of(nb, rev, rows)
        memo, pi, brute_checked = {}, {}, 0
        for g in seams:
            pi[g] = birth_probability(g, local, memo)
            other = brute(g, local, memo)
            if other is not None:
                require(other == pi[g], f"brute force differs at seam {g[:2]}")
                brute_checked += 1
        mine = theirs["levels"][level - 1]
        # the Collider replay and the registered archive agree on every seam: owners, rank, birth, probability
        require(len(mine["seams_a_b_rank_strict_probability"]) == len(seams), "different number of enrolled seams")
        for g, other in zip(seams, mine["seams_a_b_rank_strict_probability"], strict=True):
            require([g[0], g[1], g[2], int(g[3]), str(pi[g])] == other, f"seam record differs at {g[:2]}")
        births = [g for g in seams if g[3]]
        require([list(g[:2]) for g in births] == mine["settlement"]["births"], "births differ")
        require(all({int(rows[g[0], 0]), int(rows[g[1], 0])} == {0, 2} and rows[g[0], 1] == rows[g[1], 1] == 1
                    for g in births), "a birth is not a double facing a vacancy")
        # observer balls from the registered first-receipt versions
        version = np.where(receipts == 65535, -1, receipts >> 4)
        main_component = [x for x in range(n) if version[0, x] >= 0]
        require(len(main_component) == mine["main_component"], "main component differs")
        seam_of = {(g[0], g[1]): g for g in seams}

        def measures(members):
            inside = set(members)
            side = enr = real = 0
            mean = F(0)
            rim = []
            for a in members:
                for s in range(3):
                    b = int(nb[a, s])
                    if b in inside:
                        continue
                    side += 1
                    g = seam_of.get((min(a, b), max(a, b)))
                    if g:
                        enr += 1
                        rim.append((a, b))
                        mean += pi[g]
                        real += g[3]
            return {"V": len(members), "side": side, "enr": enr, "cap": matching(rim), "real": real, "mean": mean}

        balls, seen = [], set()
        for a in main_component:
            row = version[a]
            for r in range(int(row.max())):
                members = tuple(x for x in main_component if row[x] <= r)
                if members in seen:
                    continue
                seen.add(members)
                rec = measures(members)
                rec["shell"] = int(np.count_nonzero(row == r + 1))
                balls.append(rec)
        cuts = [measures((a, int(nb[a, s]))) for a in range(n) for s in range(3) if a < nb[a, s]]
        out = {"level": level, "owners": n, "enrolled_seams": len(seams), "births": [list(g[:2]) for g in births],
               "seams_checked_by_brute_force": brute_checked, "birth_probability_least": str(min(pi.values())),
               "birth_probability_greatest": str(max(pi.values())), "expected_births": str(sum(pi.values())),
               "observer_balls": len(balls), "two_cell_cuts": len(cuts), "matched_volume": {}}
        S = {"coin_count": lambda r: F(r["real"]), "mean_coin_count": lambda r: r["mean"]}
        A = {"own_boundary_words": lambda r: r["real"], "carrier_sides": lambda r: r["side"],
             "enrolled_rim_seams": lambda r: r["enr"], "rim_matching": lambda r: r["cap"],
             "shell_count": lambda r: r["shell"]}
        for fam, regions in (("observer_balls", balls), ("two_cell_cuts", cuts)):
            require(len(regions) == mine["families"][fam]["regions"], "number of regions differs")
            for sn in S:
                for an in A:
                    if an == "shell_count" and fam != "observer_balls":
                        continue
                    got = pairs(regions, S[sn], A[an], lambda r: r["V"])
                    ref = mine["families"][fam]["matched_volume"][f"{sn} against {an}"]
                    for k in ("pairs", "least", "greatest", "pooled"):
                        require(got.get(k) == ref.get(k), f"level {level} {fam} {sn} against {an}: {k} differs")
                    out["matched_volume"][f"{fam}: {sn} against {an}"] = got
        report["levels"].append(out)
        print(f"level {level}: {len(seams)} seams, {len(births)} births, {brute_checked} seams also by brute force; "
              f"every probability and every matched-volume comparison equals collider-area.json", flush=True)
    (HERE / "archive-area.json").write_text(compact(json.dumps(report, indent=1)) + "\n")


if __name__ == "__main__":
    sys.exit(main())
