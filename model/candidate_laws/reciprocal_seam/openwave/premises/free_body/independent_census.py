"""Third recomputation of the free-body census, written from the specification text alone.

From the RER root:

    python3 -B model/candidate_laws/reciprocal_seam/openwave/premises/free_body/independent_census.py

Shares no code with collider_census.mjs, release_census.py or identifiability.py and imports nothing
from the RER code or the collider. The operations are written from the SPEC.md text, the row schema
(coupled/row_schema.json) and the balanced-load formula s//2 + c*p, s//2 + (1-c)*p quoted in the
joined-seam README; the strict branch is written with the coin label collapsed. Reads only the
archived release rows (npz) of the registered runs, with NumPy and exact fractions.
Writes independent-census.json beside this file.
"""
import json
import os
import re
from fractions import Fraction
from hashlib import sha256
from itertools import combinations
from pathlib import Path

import numpy as np

RER = Path(os.environ.get("RER_ROOT") or Path(__file__).resolve().parents[6])
RUNS = RER / "model/candidate_laws/reciprocal_seam/runs"
OUT = Path(__file__).resolve().parent
RELEASE = "20261203-electric-seams-v1"
SEED = 2026120113

# SPEC.md: labels 0 vacancy, 1-3 colours, 4 weak upper, 5 weak lower, 6 double; charges in e/3.
LOAD = [0, 1, 1, 1, 1, 1, 2]
NC = [0, 1, 1, 1, 0, 0, 0]
NW = [0, 0, 0, 0, 1, 1, 2]
Q3 = [0, 1, 1, 1, 0, -3, -3]


# ---- operations written from the SPEC text, as {(left', right'): Fraction probability}
def guarded_service(x, y):
    """SPEC step 2: the coarse guard asks whether the absolute contrast is two. Strict branch sends
    a double and a vacancy to two weak load-one stocks (upper/lower in either order, each 1/2 under a
    sharp read); the quiet branch restores the staged stock."""
    if abs(LOAD[x] - LOAD[y]) == 2:
        return {(4, 5): Fraction(1, 2), (5, 4): Fraction(1, 2)}
    return {(x, y): Fraction(1)}


def full_exchange(x, y):
    return {(y, x): Fraction(1)}


def unguarded_write(x, y):
    """Changed law B from the joined-seam README text: for each coin c (amplitude 1/sqrt 2) the
    balanced output loads are s//2 + c*p, s//2 + (1-c)*p; equal loads keep their stocks; one code
    stock moves to the slot with load one; 0,2 writes the weak determinant."""
    a, b = LOAD[x], LOAD[y]
    out = {}
    for c in (0, 1):
        s = a + b
        p = s % 2
        y0, y1 = s // 2 + c * p, s // 2 + (1 - c) * p
        if a == b:
            terms = {(x, y): Fraction(1)}
        elif {x, y} == {0, 6}:
            terms = {(4, 5): Fraction(1, 2), (5, 4): Fraction(1, 2)}
        else:
            slot = {a: x, b: y}
            terms = {(slot[y0], slot[y1]): Fraction(1)}
        for k, v in terms.items():
            out[k] = out.get(k, Fraction(0)) + v / 2
    return out


def alphabet(op):
    r = {"terms": 0, "constituent_total_changed": 0, "charge_total_changed": 0, "load_one_label_leaves_its_end": 0}
    for x in range(7):
        for y in range(7):
            for (a, b), p in op(x, y).items():
                assert p > 0
                r["terms"] += 1
                r["constituent_total_changed"] += (NC[a] + NC[b], NW[a] + NW[b]) != (NC[x] + NC[y], NW[x] + NW[y])
                r["charge_total_changed"] += Q3[a] + Q3[b] != Q3[x] + Q3[y]
                r["load_one_label_leaves_its_end"] += (LOAD[x] == 1 and a != x) or (LOAD[y] == 1 and b != y)
    return r


# ---- archived release rows, decoded from the row schema
def decode(level):
    with np.load(RUNS / f"level{level}-seed{SEED}.npz", allow_pickle=False) as z:
        rows = np.array(z["primary_rows"])
        nb = np.array(z["neighbors"]).astype(np.int64)
        rev = np.array(z["reverse"]).astype(np.int64)
    return rows, nb, rev


def codes(load, payload):
    if load == 0:
        return [0]
    if load == 2:
        return [6]
    return [4, 5] if payload == 2 else [1, 2, 3, 4, 5]


def sphere(level):
    rows, nb, rev = decode(level)
    n = len(rows)
    load = rows[:, 1].astype(int)
    payload = rows[:, 2].astype(int)
    offered = rows[:, 7].astype(int)
    status = {0: 0, 1: 0, 3: 0, "exterior": 0}  # each service is recorded at both of its ends
    for i in range(n):
        for s in range(3):
            w = int(rows[i, 4 + s])
            if w == 255:
                status["exterior"] += 1
            else:
                status[w >> 4] += 1
    assert all(status[k] % 2 == 0 for k in (0, 1, 3))
    enrolled = lambda i, s: bool(offered[i] >> s & 1) and bool(offered[nb[i, s]] >> rev[i, s] & 1)
    singles = [i for i in range(n) if load[i] == 1]
    res = {
        "owners": n,
        "primary_services_quiet_strict_abstained": [status[k] // 2 for k in (0, 1, 3)],
        "settled_loads": [int((load == v).sum()) for v in range(3)],
        "singles": len(singles),
        "prepared": sum(payload[i] == 1 for i in singles),
        "formed": sum(payload[i] == 2 for i in singles),
        "enrolled_contacts_with_abs_contrast_two": sum(
            1 for i in range(n) for s in range(3) if nb[i, s] > i and enrolled(i, s) and abs(load[i] - load[nb[i, s]]) == 2),
    }
    per = {name: {"instances": 0, "instances_moving": 0, "singles_moved": 0, "expected_transfers": Fraction(0),
                  "instances_changing_totals": 0}
           for name in ("native_service", "abstention", "exchange", "exchange_then_inverse", "unguarded_write")}
    receipts_with_single = 0
    for i in singles:
        moved = set()
        for s in range(3):
            j = int(nb[i, s])
            en = enrolled(i, s)
            w = int(rows[i, 4 + s])
            if w != 255 and (w >> 4) != 3 and (w & 3) == 1:
                receipts_with_single += 1
            ops = {"abstention": lambda x, y: {(x, y): Fraction(1)}} if not en else {
                "native_service": guarded_service, "exchange": full_exchange,
                "exchange_then_inverse": lambda x, y: {k2: p1 * p2 for k1, p1 in full_exchange(x, y).items()
                                                       for k2, p2 in full_exchange(*k1).items()},
                "unguarded_write": unguarded_write}
            for name, op in ops.items():
                rec = per[name]
                rec["instances"] += 1
                mv = tot = False
                psum, cnt = Fraction(0), 0
                for x in codes(load[i], payload[i]):
                    for y in codes(load[j], payload[j]):
                        pm = Fraction(0)
                        for (a, b), p in op(x, y).items():
                            if x != y and a == y and b == x:
                                pm += p
                            if (NC[a] + NC[b], NW[a] + NW[b]) != (NC[x] + NC[y], NW[x] + NW[y]):
                                tot = True
                        if pm:
                            mv = True
                        if x != y:
                            psum += pm
                            cnt += 1
                if mv:
                    rec["instances_moving"] += 1
                    moved.add(name)
                rec["instances_changing_totals"] += tot
                if cnt:
                    rec["expected_transfers"] += psum / cnt
        for name in moved:
            per[name]["singles_moved"] += 1
    for rec in per.values():
        rec["expected_transfers"] = str(rec["expected_transfers"])
    res["operations"] = per
    res["release_receipts_with_single_present"] = receipts_with_single
    # identifiability classes and pair sorting by (Delta colour, Delta weak)
    cls = ["vac" if load[i] == 0 else "dbl" if load[i] == 2 else ("formed" if payload[i] == 2 else "prepared") for i in range(n)]
    content = {"vac": {(0, 0)}, "dbl": {(0, 2)}, "formed": {(0, 1)}, "prepared": {(1, 0), (0, 1)}}
    tally = {"invariant_every_component": 0, "matching_component_only": 0, "cross_sector": 0}
    by_pair = {}
    for a, b in combinations(range(n), 2):
        da = {(c2[0] - c1[0], c2[1] - c1[1]) for c1 in content[cls[a]] for c2 in content[cls[b]]}
        key = "invariant_every_component" if da == {(0, 0)} else "matching_component_only" if (0, 0) in da else "cross_sector"
        tally[key] += 1
        k = tuple(sorted((cls[a], cls[b])))
        by_pair[" vs ".join(k)] = by_pair.get(" vs ".join(k), 0) + 1
    res["identifiability_pairs"] = tally
    res["identifiability_by_class_pair"] = dict(sorted(by_pair.items()))
    return res


# ---- held-reference detector written from its closed form, numpy only
def blades():
    out = []
    for a in range(4):
        m = np.zeros((5, 5), complex); m[a, a] = 1; m[a + 1, a + 1] = -1
        out.append((f"{a}{a}-{a+1}{a+1}", m))
    for a, b in combinations(range(5), 2):
        m = np.zeros((5, 5), complex); m[a, b] = m[b, a] = 1
        out.append((f"{a}{b}_re", m))
        m = np.zeros((5, 5), complex); m[b, a] = 1j; m[a, b] = -1j
        out.append((f"{a}{b}_im", m))
    return out


def held_plus(op, blade):
    adj = op.conj().T
    return 0.5 + (np.conj(np.trace(op)) * np.trace(blade @ op) - np.trace(op) * np.trace(blade @ adj)) / (50j)


def vacuum_referenced(op, blade):
    """A second reader, not a registered detector: compares the stock with a fixed external reference
    inside the same five-code block instead of its own held copy."""
    return 0.5 + (np.trace(blade @ op) - np.trace(blade @ op.conj().T)) / (10j)


def phases():
    arms = {"common": [1] * 5, "colour_vs_weak": [0, 0, 0, 1, 1], "upper_vs_lower": [0, 0, 0, 0, 1],
            "common_plus_colour_vs_weak": [1, 1, 1, 2, 2]}
    out = {}
    for name, k in arms.items():
        op = np.diag([1j ** e for e in k])
        for reader in (held_plus, vacuum_referenced):
            vals = {bn: held for bn, b in blades() if abs((held := reader(op, b)) - 0.5) > 1e-12}
            out[f"{name}/{reader.__name__}"] = {bn: str(Fraction(v.real).limit_denominator(1000)) for bn, v in vals.items()}
    return out


def face_step():
    # One triangle 0-1-2; seam values E on oriented edges (0,1),(1,2),(2,0); one face with boundary C.
    E = {(0, 1): Fraction(3), (1, 2): Fraction(0), (2, 0): Fraction(3)}
    h = Fraction(1, 3)
    B = -h * sum(E.values())  # B' = B - h C^T E with B = 0
    E2 = {e: v + h * B for e, v in E.items()}  # E' = E + h C B'
    return {str(k): str(v) for k, v in E2.items()}


def compact(obj):
    text = json.dumps(obj, indent=1, default=int)
    return re.sub(r"\[\s+([-\w.,\s\"/]+?)\s+\]", lambda m: "[" + re.sub(r",\s+", ", ", m.group(1)) + "]", text) + "\n"


def main():
    result = {
        "release": RELEASE, "seed": SEED,
        "inputs": {"archived_rows_npz_sha256": {f"L{k}": sha256((RUNS / f"level{k}-seed{SEED}.npz").read_bytes()).hexdigest() for k in (1, 2)}},
        "alphabet": {"guarded_service": alphabet(guarded_service), "full_exchange": alphabet(full_exchange),
                     "unguarded_write": alphabet(unguarded_write)},
        "L1": sphere(1), "L2": sphere(2),
        "phase_directions": phases(),
        "face_step_from_3_0_3": face_step(),
    }
    text = compact(result)
    (OUT / "independent-census.json").write_text(text)
    print(text, end="")


if __name__ == "__main__":
    main()
