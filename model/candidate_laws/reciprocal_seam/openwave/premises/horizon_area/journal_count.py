"""The joint journal of the observers of complete Reciprocal Seam spheres, with the registered Python engine.

From the RER root, after collider_journals.mjs:

    python3 -B model/candidate_laws/reciprocal_seam/openwave/premises/horizon_area/journal_count.py

Shares no code with collider_journals.mjs.
  A. Closed forms (SymPy): the Shannon entropy of the joint journal over the supplied preparation draws,
     h_L + (3/2) H_b(q) bits per cell, and the base-2 logarithm of the number of distinct joint journals,
     log2(3) + 3/2 bits per cell, at the registered offer probability 15/16 and at 7/8 and 15/32.
  B. The archived release rows of the complete Level 1 to 4 spheres of seed 2026120113: counts, a decoder
     that rebuilds the home loads and the enrolled gateways from the archived journals alone, and the
     registered engine as the check of those journals (journal digest against the run manifest).
  C. An exhaustive enumeration of sub-ensembles of the archived Level 1 and Level 2 spheres. Every joint
     journal is written by the registered engine; the distinct journals are counted and their Shannon
     entropy is computed with exact rational weights at each offer probability.
  D. What the journals do not hold: the offer patterns of an abstained gateway.
Writes journal-count.json beside this file.
"""
import json
import os
import re
import sys
from collections import Counter, defaultdict
from fractions import Fraction
from hashlib import sha256
from itertools import product
from math import log2, prod
from pathlib import Path

import numpy as np
import sympy as sp

HERE = Path(__file__).resolve().parent
RER = Path(os.environ.get("RER_ROOT") or Path(__file__).resolve().parents[6])
sys.path.insert(0, str(RER))

from model.candidate_laws.reciprocal_seam.engine import native_inputs, observer_journal, simulate  # noqa: E402

RELEASE = "20261203-electric-seams-v1"
SEED = 2026120113
RUNS = RER / "model/candidate_laws/reciprocal_seam/runs"
# Release run manifests levelN/manifest.json in the release's observations folder.
MANIFEST_SHA256 = {1: "af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3",
                   2: "1224d7926950ec05890252f9d3f1fd155bd05520b7ec89dd8f98c8635c094594",
                   3: "3d219cfc680b34b9ac5a66d3b6e870b5d0a23f1e7370322791dee0dac3801135",
                   4: "c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6"}
MISSING = 65535
P_STAR = sp.Rational("1.6309682414")
P_LOAD = (Fraction(1, 7), Fraction(5, 7), Fraction(1, 7))           # SPEC: sharp home loads 0, 1, 2
ARMS = {"15/16": Fraction(15, 16), "7/8": Fraction(7, 8), "15/32": Fraction(15, 32)}   # offer per endpoint


def file_sha(path):
    return sha256(Path(path).read_bytes()).hexdigest()


# ---------------------------------------------------------------- A. closed forms
def closed_forms():
    log2s = lambda x: sp.log(x, 2)
    hb = lambda p: -(p * log2s(p) + (1 - p) * log2s(1 - p))
    h_load = log2s(7) - sp.Rational(5, 7) * log2s(5)
    quarter_bits = P_STAR / 4 / sp.log(2)
    count = log2s(3) + sp.Rational(3, 2)
    num = lambda x, d=13: str(sp.N(x, d))
    arms = {}
    for name, p in ARMS.items():
        q = sp.Rational(p.numerator, p.denominator) ** 2
        shannon = h_load + sp.Rational(3, 2) * hb(q)
        arms[name] = {"enrollment_probability": str(q), "h_enrolled_gateway_bits": num(hb(q)),
                      "shannon_bits_per_cell": num(shannon), "shannon_ratio_to_quarter_area": num(shannon / quarter_bits, 5),
                      "count_bits_per_cell": num(count), "count_ratio_to_quarter_area": num(count / quarter_bits, 5)}
    # A rational floor of the home-value entropy in nats: ln x >= 1 - 1/x gives (2/7)(6/7) + (5/7)(2/7) = 22/49.
    floor = sp.Rational(2, 7) * sp.Rational(6, 7) + sp.Rational(5, 7) * sp.Rational(2, 7)
    return {"h_home_value_bits": num(h_load), "h_home_value_exact": "log2(7) - (5/7) log2(5)",
            "quarter_area_bits_per_cell": num(quarter_bits), "quarter_area_nats_per_cell": num(P_STAR / 4),
            "count_exact": "log2(3) + 3/2", "arms": arms,
            "rational_floor_of_home_value_entropy_nats": str(floor),
            "floor_exceeds_quarter_area_nats": bool(floor > P_STAR / 4),
            "pixel_bound_of_the_lean_statement": "17/10",
            "floor_exceeds_quarter_of_that_bound": bool(floor > sp.Rational(17, 10) / 4)}, float(h_load)


# ---------------------------------------------------------------- B. archived spheres
def load(level):
    path = RUNS / f"level{level}-seed{SEED}.npz"
    listed = next(r for r in json.loads((RUNS / "manifest.json").read_text())["runs"] if r["level"] == level)
    if file_sha(path) != listed["archive_sha256"]:
        raise SystemExit(f"{path.name} differs from the archive digest in runs/manifest.json")
    with np.load(path, allow_pickle=False) as z:
        return {k: z[k] for k in z.files}, listed


def decode(packed):
    """Home loads and enrolled gateways from the archived journals alone.

    Entry [owner, origin] packs version << 4 | value << 2 | supplying slot.
    """
    n = len(packed)
    got = packed != MISSING
    version, value, slot = (packed >> 4).astype(np.int64), (packed >> 2 & 3).astype(np.int64), (packed & 3).astype(np.int64)
    loads, disagreements = np.full(n, -1), 0
    for origin in range(n):
        seen = np.unique(value[got[:, origin], origin])
        disagreements += len(seen) - 1
        loads[origin] = seen[0]
    peers = np.full((n, 3), -1)
    for owner, origin in zip(*np.nonzero(got & (version == 1))):
        peers[owner, slot[owner, origin]] = origin
    return loads, peers, disagreements, got, version


def archived_spheres():
    rows_out = []
    for level in (1, 2, 3, 4):
        a, listed = load(level)
        graph, reverse, rows, packed = a["neighbors"], a["reverse"], a["primary_rows"], a["first_receipts"]
        n = len(rows)
        ports, loads = native_inputs(graph, reverse, rows)
        decisions = rows[:, 4:7] >> 4
        strict, quiet, abstained = (int((decisions == k).sum()) // 2 for k in (1, 0, 3))
        dec_loads, dec_peers, disagreements, got, version = decode(packed)
        true_peers = np.full((n, 3), -1)
        for i, row in enumerate(ports):
            for s, j in row:
                true_peers[i, s] = j
        sizes = Counter(int(x) for x in got.sum(axis=1))
        row = {"level": level, "cells": n, "primary_rows_sha256": listed["primary_rows_sha256"],
               "enrolled_gateways": sum(map(len, ports)) // 2,
               "home_load_histogram": [int((np.asarray(loads) == v).sum()) for v in (0, 1, 2)],
               "offers_made": int(sum(bin(int(x) & 7).count("1") for x in rows[:, 7])),
               "primary": {"strict": strict, "quiet": quiet, "abstained": abstained},
               "component_sizes": sorted(size for size, owners in sizes.items() for _ in range(owners // size)),
               "origin_entries_all_observers": int(got.sum()),
               "versions_all_observers": int(sum(version[i][got[i]].max() + 1 for i in range(n))),
               "decoder_from_archived_journals": {
                   "home_loads_recovered": int((dec_loads == np.asarray(loads)).sum()), "of": n,
                   "enrolled_gateways_recovered_exactly": bool(np.array_equal(dec_peers, true_peers)),
                   "value_disagreements_between_holders": int(disagreements)}}
        if level <= 3:
            def check(owner, distance, slot, packed=packed, loads=np.asarray(loads, dtype=np.uint8)):
                obtained = packed[owner] != MISSING
                if not (np.array_equal(obtained, distance != 2**32 - 1)
                        and np.array_equal(packed[owner][obtained] >> 4, distance[obtained])
                        and np.array_equal(packed[owner][obtained] & 3, slot[obtained])
                        and np.array_equal(packed[owner][obtained] >> 2 & 3, loads[obtained])):
                    raise SystemExit("an archived journal differs from the registered engine")
            sim = simulate(ports, loads, on_owner=check)
            row["registered_engine"] = {"archived_journals_equal_engine_journals": True,
                                        "journal_sha256_equals_run_manifest": sim["journal_sha256"] == listed["journal_sha256"]}
        rows_out.append(row)
    return rows_out


def agreement_with_collider(spheres):
    path = HERE / "collider-journals.json"
    if not path.exists():
        return {"collider_journals_json": "absent: run collider_journals.mjs first"}
    js = json.loads(path.read_text())["registered_seed"]
    out = []
    for j in js:
        p = next(r for r in spheres if r["level"] == j["level"])
        out.append({"level": j["level"], "all_counts_equal": (
            j["enrolled_gateways"] == p["enrolled_gateways"] and j["home_load_histogram"] == p["home_load_histogram"]
            and j["offers_made"] == p["offers_made"] and j["primary"] == p["primary"]
            and j["component_sizes"] == p["component_sizes"]
            and j["journal"]["origin_entries_all_observers"] == p["origin_entries_all_observers"]
            and j["journal"]["versions_all_observers"] == p["versions_all_observers"])})
    return {"collider_journals_json_sha256": file_sha(path), "levels": out}


# ---------------------------------------------------------------- C. exhaustive sub-ensembles
def joint_journal_digest(ports, loads):
    """A digest of what the journals hold and nothing else: every observer's journal as written by the engine."""
    h = sha256()
    for observer in range(len(ports)):
        h.update(json.dumps(observer_journal(ports, loads, observer), sort_keys=True).encode())
    return h.hexdigest()


def sub_ensemble(level, owners, gates, h_load):
    """Vary the home loads of `owners` and the enrollment of the first `gates` native gateways over all values."""
    a, _ = load(level)
    graph, reverse, rows = a["neighbors"], a["reverse"], a["primary_rows"]
    base_ports, base_loads = native_inputs(graph, reverse, rows)
    n = len(rows)
    varied = []
    for i in range(n):
        for s in range(3):
            if i < graph[i, s] and len(varied) < gates:
                varied.append((i, s, int(graph[i, s]), int(reverse[i, s])))
    journals = defaultdict(list)                       # digest -> list of (values, bits)
    for values in product((0, 1, 2), repeat=len(owners)):
        for bits in product((0, 1), repeat=len(varied)):
            loads = list(base_loads)
            for owner, v in zip(owners, values):
                loads[owner] = v
            ports = [list(row) for row in base_ports]
            for (i, s, j, t), on in zip(varied, bits):
                ports[i] = [(x, y) for x, y in ports[i] if x != s]
                ports[j] = [(x, y) for x, y in ports[j] if x != t]
                if on:
                    ports[i].append((s, j)); ports[j].append((t, i))
            journals[joint_journal_digest(ports, loads)].append((values, bits))
    arms = {}
    for name, p in ARMS.items():
        q = p * p
        weight = {d: sum(prod(P_LOAD[v] for v in values) * prod(q if on else 1 - q for on in bits)
                         for values, bits in members) for d, members in journals.items()}
        assert sum(weight.values()) == 1
        entropy = -sum(float(w) * log2(w) for w in weight.values())
        closed = len(owners) * h_load + len(varied) * -(float(q) * log2(q) + float(1 - q) * log2(1 - q))
        arms[name] = {"shannon_bits_enumerated": entropy, "shannon_bits_closed_form": closed,
                      "difference": entropy - closed}
    configurations = sum(len(m) for m in journals.values())
    return {"level": level, "cells": n, "varied_owners": list(owners), "varied_gateways": [[i, s] for i, s, _, _ in varied],
            "configurations": configurations, "distinct_joint_journals": len(journals),
            "log2_distinct_joint_journals": log2(len(journals)),
            "count_closed_form": len(owners) * log2(3) + len(varied), "arms": arms}


# ---------------------------------------------------------------- D. what the journals do not hold
def offer_control():
    """At every abstained gateway of Level 1 the offer patterns that keep it abstained give one joint journal."""
    a, _ = load(1)
    graph, reverse, rows = a["neighbors"], a["reverse"], a["primary_rows"]
    n = len(rows)
    base = joint_journal_digest(*native_inputs(graph, reverse, rows))
    abstained = [(i, s, int(graph[i, s]), int(reverse[i, s])) for i in range(n) for s in range(3)
                 if i < graph[i, s] and (rows[i, 4 + s] >> 4) == 3]
    same = patterns = 0
    for i, s, j, t in abstained:
        for mine, theirs in ((1, 0), (0, 1), (0, 0)):
            changed = rows.copy()
            changed[i, 7] = (int(changed[i, 7]) & (255 ^ (1 << s))) | (mine << s)
            changed[j, 7] = (int(changed[j, 7]) & (255 ^ (1 << t))) | (theirs << t)
            patterns += 1
            same += joint_journal_digest(*native_inputs(graph, reverse, changed)) == base
    return {"abstained_gateways": len(abstained), "offer_patterns_tried": patterns,
            "patterns_with_identical_joint_journal": same}


def compact(obj):
    """Indented JSON with every list of numbers or short strings on one line."""
    text = json.dumps(obj, indent=1)
    return re.sub(r"\[\s+([-\w.,\s\"/]+?)\s+\]", lambda m: "[" + re.sub(r",\s+", ", ", m.group(1)) + "]", text) + "\n"


def main():
    forms, h_load = closed_forms()
    result = {"release": RELEASE, "seed": SEED, "inputs": {
        "release_manifest_sha256": {f"L{k}": v for k, v in MANIFEST_SHA256.items()},
        "archived_rows_npz_sha256": {f"L{k}": file_sha(RUNS / f"level{k}-seed{SEED}.npz") for k in (1, 2, 3, 4)},
        "runs_manifest_json_sha256": file_sha(RUNS / "manifest.json"),
        "engine_py_sha256": file_sha(RER / "model/candidate_laws/reciprocal_seam/engine.py")}}
    result["closed_forms"] = forms
    spheres = archived_spheres()
    result["archived_spheres"] = spheres
    result["collider_path_agrees"] = agreement_with_collider(spheres)
    result["sub_ensembles"] = [sub_ensemble(1, (0, 1, 2), 4, h_load), sub_ensemble(2, (0, 5), 3, h_load)]
    result["offer_control_level_1"] = offer_control()
    text = compact(result)
    (HERE / "journal-count.json").write_text(text)
    print(text, end="")


if __name__ == "__main__":
    main()
