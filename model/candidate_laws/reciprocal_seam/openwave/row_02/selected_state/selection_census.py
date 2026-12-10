"""Row 02, first clause: which state the registered primary service selects, and which it does not.

Reads the completed native comparison on all 49 ordered label pairs and the gateway
receipts of archived runs. Criteria and controls: prereg.json beside this file.
"""

import argparse
from fractions import Fraction
from hashlib import file_digest
import json
from math import sqrt
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[5]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from model.candidate_laws.reciprocal_seam import electric  # noqa: E402

ARCHIVE = Path("/Volumes/My Passport/OPH Universes/Reciprocal Seam/20261203-electric-seams-v1/observations")
RELEASE = "20261203-electric-seams-v1"
RECEIPT = HERE / "receipt.json"
LABELS = ("vacancy", "colour 1", "colour 2", "colour 3", "weak upper", "weak lower", "double")
LOADS = (0, 1, 1, 1, 1, 1, 2)
WEAK_UPPER, WEAK_LOWER = 4, 5
RUNS = {
    "level1": "af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3",
    "level2": "1224d7926950ec05890252f9d3f1fd155bd05520b7ec89dd8f98c8635c094594",
    "level202-r3000": "4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47",
}
EARLIER = {  # readings of earlier receipts, named in prereg.json under K5
    "level202-r3000": {"strict": 577724, "charged_at_former_vacancy": 288965},
    "level1": {"strict": 3, "quiet": 102, "abstained": 15, "settled_loads": [9, 62, 9]},
    "level2": {"strict": 20, "quiet": 391, "abstained": 69, "settled_loads": [29, 263, 28]},
}


def digest(path):
    with path.open("rb") as reader:
        return file_digest(reader, "sha256").hexdigest()


def as_fraction(value):
    """Exact square of an amplitude 1, 1/2, -1/2 or sqrt(2)/2."""
    squared = value * value
    if isinstance(squared, int):
        return Fraction(squared)
    return Fraction(int(squared.p), int(squared.q))


# ---------------------------------------------------------------- law table


def registered(left, right):
    out = {}
    for term in electric.repair_terms(left, right):
        key = (term.left, term.right)
        out[key] = out.get(key, Fraction(0)) + as_fraction(term.amplitude)
    return out


def withheld(left, right):
    return {(left, right): Fraction(1)}


def guard_removed(left, right):
    from model.experiments.joined_seam.replay import charged_write

    out = {}
    for (_, _, x, y), amplitude in charged_write(left, right).items():
        out[(x, y)] = out.get((x, y), Fraction(0)) + as_fraction(amplitude)
    return out


def full_exchange(left, right):
    term = electric.swap_term(left, right)
    return {(term.left, term.right): Fraction(1)}


def table(operation):
    """Which of the 49 ordered inputs an operation returns, and what it writes otherwise."""
    changed, holds_single = [], 0
    for left in range(7):
        for right in range(7):
            out = operation(left, right)
            if sum(out.values()) != 1:
                raise ValueError("Outcome probabilities do not sum to one")
            if any(LOADS[x] + LOADS[y] != LOADS[left] + LOADS[right] for x, y in out):
                raise ValueError("An outcome changes the total load")
            repeat = out.get((left, right), Fraction(0))
            if repeat != 1:
                holds_single += 1 in (LOADS[left], LOADS[right])
                changed.append({
                    "input": [LABELS[left], LABELS[right]],
                    "repeat_probability": str(repeat),
                    "outcomes": {f"{LABELS[x]} | {LABELS[y]}": str(p) for (x, y), p in sorted(out.items())},
                })
    return {"inputs": 49, "returned_with_probability_one": 49 - len(changed), "changed": len(changed),
            "changed_inputs_holding_a_load_one_stock": holds_single, "changed_inputs": changed}


def law_tables():
    tables = {name: table(op) for name, op in (
        ("registered_service", registered), ("K1_withheld_write", withheld),
        ("K2_guard_removed", guard_removed), ("K3_full_exchange", full_exchange))}
    reg = tables["registered_service"]
    weak_pair = {f"{LABELS[WEAK_UPPER]} | {LABELS[WEAK_LOWER]}", f"{LABELS[WEAK_LOWER]} | {LABELS[WEAK_UPPER]}"}
    inputs = sorted(tuple(row["input"]) for row in reg["changed_inputs"])
    criteria = {
        "T_law_table": inputs == [("double", "vacancy"), ("vacancy", "double")]
        and all(set(row["outcomes"]) == weak_pair and row["repeat_probability"] == "0"
                for row in reg["changed_inputs"]),
        "K1_withheld_write": tables["K1_withheld_write"]["changed"] == 0,
        "K2_guard_removed": tables["K2_guard_removed"]["changed_inputs"] != reg["changed_inputs"]
        and tables["K2_guard_removed"]["changed_inputs_holding_a_load_one_stock"] > 0,
        "K3_full_exchange": tables["K3_full_exchange"]["returned_with_probability_one"] == 7,
    }
    return tables, criteria


# ------------------------------------------------------------------- census


def load_run(archive, run):
    """Authenticate one archived run against its manifest and return its arrays in memory."""
    folder = archive / run
    manifest = folder / "manifest.json"
    if digest(manifest) != RUNS[run]:
        raise ValueError(f"Manifest of {run} differs from the registered digest")
    registry = json.loads(manifest.read_text())
    if registry["release"] != RELEASE:
        raise ValueError("Wrong release")
    material = folder / "material"
    owners = json.loads((material / "geometry.json").read_text())["owners"]
    layout = {"rows.u8": ("u1", (owners, 48)), "electric.i8": ("i1", (owners, 8)),
              "neighbors.u32": ("<u4", (owners, 3)), "reverse.u8": ("u1", (owners, 3))}
    if (material / "core-mask.u8").exists():
        layout["core-mask.u8"] = ("u1", (owners,))
    hashes = {}
    for name in layout:
        hashes[name] = digest(material / name)
        if hashes[name] != registry["files"][f"{run}/material/{name}"]["sha256"]:
            raise ValueError(f"{name} of {run} differs from its manifest digest")
    data = {name: np.memmap(material / name, mode="r", dtype=kind, shape=shape)
            for name, (kind, shape) in layout.items()}
    arrays = {
        "rows": np.ascontiguousarray(data["rows.u8"][:, :14]),
        "flux": np.ascontiguousarray(data["electric.i8"]),
        "graph": np.ascontiguousarray(data["neighbors.u32"]),
        "reverse": np.ascontiguousarray(data["reverse.u8"]),
        "core": (np.ascontiguousarray(data["core-mask.u8"]).astype(bool) if "core-mask.u8" in data
                 else np.ones(owners, dtype=bool)),
    }
    return arrays, {"manifest_sha256": RUNS[run], "owners": int(owners), "input_sha256": hashes}


def census(rows, flux, graph, reverse, core):
    """One pass over every seam whose two endpoints are core owners."""
    owners = len(rows)
    initial, settled, payload, partner_slot = (rows[:, k] for k in range(4))
    receipts = rows[:, 4:7]
    depth = np.ascontiguousarray(rows[:, 8:14]).view("<u2")
    charge0, charge1 = flux[:, 5].astype(np.int16), flux[:, 6].astype(np.int16)

    valid = graph < owners
    peer = np.where(valid, graph, 0).astype(np.int64)
    home = np.broadcast_to(np.arange(owners, dtype=np.int64)[:, None], (owners, 3))
    once = valid & core[:, None] & core[peer] & (home < peer)
    i, s = np.nonzero(once)
    j = peer[i, s]
    t = reverse[i, s].astype(np.int64)
    geometry_ok = (t < 3) & (graph[j, np.minimum(t, 2)] == i)
    t = np.minimum(t, 2)

    wi, wj = receipts[i, s], receipts[j, t]
    di, dj = depth[i, s], depth[j, t]
    ki, kj = wi >> 4, wj >> 4
    si, pi, sj, pj = wi & 3, (wi >> 2) & 3, wj & 3, (wj >> 2) & 3
    fi, fj = flux[i, s].astype(np.int16), flux[j, t].astype(np.int16)
    exterior = (wi == 255) | (wj == 255)
    mirror = geometry_ok & ~exterior & (ki == kj) & (di == dj) & (si == pj) & (pi == sj)

    strict = (ki == 1) | (kj == 1)
    quiet = (ki == 0) & (kj == 0)
    abstained = ~strict & ~quiet
    served = strict | quiet
    service_20 = ((si == 2) & (pi == 0)) | ((si == 0) & (pi == 2))
    settled_20 = ((settled[i] == 2) & (settled[j] == 0)) | ((settled[i] == 0) & (settled[j] == 2))
    own_one = (si == 1) | (sj == 1)

    pair_charge = np.sort(np.stack([charge1[i], charge1[j]]), axis=0)
    p1_ok = (
        (ki == 1) & (kj == 1) & service_20 & (si == pj) & (pi == sj)
        & (settled[i] == 1) & (settled[j] == 1) & (payload[i] == 2) & (payload[j] == 2)
        & (partner_slot[i] == s) & (partner_slot[j] == t)
        & (pair_charge[0] == -3) & (pair_charge[1] == 0)
        & (fi == -fj) & (fi == charge1[i] - charge0[i]) & (fj == charge1[j] - charge0[j])
    )
    p3_ok = quiet & (fi == 0) & (fj == 0)

    # Owner readings, taken on every receipt of a core owner.
    kinds = receipts >> 4
    read_one = ((receipts != 255) & (kinds <= 1) & ((receipts & 3) == 1)).any(axis=1) & core
    prepared_one = core & (initial == 1)

    charged_is_i = charge1[i] == -3
    charged = np.where(charged_is_i, i, j)
    formed = core & (payload == 2)
    with_partner = formed & (partner_slot < 3)
    birth_depth = np.zeros(owners, dtype=np.uint16)
    who = np.nonzero(with_partner)[0]
    birth_depth[who] = depth[who, partner_slot[who]]
    partner = np.zeros(owners, dtype=np.int64)
    partner[who] = peer[who, partner_slot[who]]
    enclosed = with_partner & core[partner] & valid[np.arange(owners), np.minimum(partner_slot, 2)]
    later = ((depth > birth_depth[:, None]) & (depth < 65535)).sum(axis=1)

    def count(mask):
        return int(np.count_nonzero(mask))

    kind_name = np.where(strict, 1, np.where(quiet, 0, 2))
    low, high = np.minimum(si, pi), np.maximum(si, pi)
    contingency = {}
    for k, name in ((0, "quiet"), (1, "strict"), (2, "abstained")):
        for a in range(4):
            for b in range(a, 4):
                n = count((kind_name == k) & (low == a) & (high == b))
                if n:
                    contingency[f"{name} {a}-{b}"] = n

    strict_n = count(strict)
    at_vacancy = count(strict & (initial[charged] == 0))
    z = (at_vacancy - strict_n / 2) / sqrt(strict_n / 4) if strict_n else None
    core_n = count(core)
    return {
        "core_owners": core_n,
        "core_seams": int(len(i)),
        "seams_by_kind": {"quiet": count(quiet), "strict": strict_n, "abstained": count(abstained)},
        "service_loads_by_kind": contingency,
        "P1_formation": {"strict_seams": strict_n, "violations": count(strict & ~p1_ok)},
        "P2_unselected_state": {
            "strict_seams_with_service_loads_2_0": count(strict & service_20),
            "quiet_seams_with_service_loads_2_0": count(quiet & service_20),
            "served_seams_with_settled_loads_2_0": count(served & settled_20),
        },
        "P3_localization": {
            "served_seams_with_an_endpoint_reading_own_load_one": count(served & own_one),
            "violations_on_seams": count(served & own_one & ~p3_ok),
            "core_owners_reading_own_load_one": count(read_one),
            "of_these_not_settled_at_load_one": count(read_one & (settled != 1)),
            "core_owners_prepared_at_load_one": count(prepared_one),
            "of_these_not_settled_as_prepared_single": count(prepared_one & ((settled != 1) | (payload != 1))),
        },
        "P4_shared_record": {"violations": count(~mirror), "violations_on_served_seams": count(~mirror & served),
                             "violations_on_abstained_seams": count(~mirror & abstained)},
        "prepared_loads": [count(core & (initial == n)) for n in range(3)],
        "settled_loads": [count(core & (settled == n)) for n in range(3)],
        "L1_second_carrier": {
            "core_owners_settled_at_load_two": count(core & (settled == 2)),
            "of_these_reading_charge_minus_3_thirds": count(core & (settled == 2) & (charge1 == -3)),
            "core_owners_prepared_at_load_two": count(core & (initial == 2)),
        },
        "L2_unserved_contact": {"abstained_seams_with_settled_loads_2_0": count(abstained & settled_20)},
        "L3_prepared_and_formed": {
            "settled_at_load_one_prepared_code_stock": count(core & (settled == 1) & (payload == 1)),
            "settled_at_load_one_formed_weak_half": count(core & (settled == 1) & (payload == 2)),
            "charge_minus_3_thirds_formed_weak_half": count(formed & (charge1 == -3)),
            "charge_minus_3_thirds_prepared_code_stock": count(core & (payload == 1) & (charge1 == -3)),
            "charge_minus_3_thirds_double": count(core & (settled == 2) & (charge1 == -3)),
        },
        "L4_charge_address": {"strict_seams": strict_n, "charged_endpoint_is_the_former_vacancy": at_vacancy,
                              "z_against_one_half": None if z is None else round(z, 4),
                              "within_99_percent": None if z is None else abs(z) < 2.576},
        "later_services_at_formed_halves_with_partner_in_core": {
            "charged": int(later[enclosed & (charge1 == -3)].sum()),
            "neutral": int(later[enclosed & (charge1 == 0)].sum()),
        },
    }


def passes(result):
    p1, p2, p3, p4 = (result[k] for k in ("P1_formation", "P2_unselected_state", "P3_localization", "P4_shared_record"))
    return {
        "P1_formation": p1["strict_seams"] > 0 and p1["violations"] == 0,
        "P2_unselected_state": p2["quiet_seams_with_service_loads_2_0"] == 0
        and p2["served_seams_with_settled_loads_2_0"] == 0,
        "P3_localization": p3["violations_on_seams"] == 0 and p3["of_these_not_settled_at_load_one"] == 0
        and p3["of_these_not_settled_as_prepared_single"] == 0,
        "P4_shared_record": p4["violations"] == 0,
    }


def planted(arrays):
    """K4: three single changes on a copy of the Level 1 arrays; each has to be reported."""
    base = census(**arrays)
    rows, graph, reverse = arrays["rows"], arrays["graph"], arrays["reverse"]

    def seams(kind, own_load=None):
        for i in range(len(rows)):
            for s in range(3):
                j, t = int(graph[i, s]), int(reverse[i, s])
                word = int(rows[i, 4 + s])
                if i < j and word != 255 and word >> 4 == kind and (own_load is None or word & 3 == own_load):
                    return i, s, j, t
        raise ValueError("No seam of the requested kind")

    def run(change):
        copy = dict(arrays, rows=rows.copy())
        change(copy["rows"])
        return passes(census(**copy))

    def a(r):
        i, s, j, t = seams(0, 1)
        r[i, 4 + s] = (r[i, 4 + s] & 0x0F) | 0x10
        r[j, 4 + t] = (r[j, 4 + t] & 0x0F) | 0x10

    def b(r):
        i, s, j, t = seams(1)
        r[i, 4 + s] &= 0x0F
        r[j, 4 + t] &= 0x0F

    def c(r):
        i, s, _, _ = seams(0)
        r[i, 4 + s] ^= 0x04

    after = {"a_quiet_seam_at_a_single_made_strict": run(a), "b_strict_seam_made_quiet": run(b),
             "c_peer_load_changed_at_one_end": run(c)}
    reported = {
        "a_reports_P3": not after["a_quiet_seam_at_a_single_made_strict"]["P3_localization"],
        "b_reports_P1_or_P2": not (after["b_strict_seam_made_quiet"]["P1_formation"]
                                   and after["b_strict_seam_made_quiet"]["P2_unselected_state"]),
        "c_reports_P4": not after["c_peer_load_changed_at_one_end"]["P4_shared_record"],
    }
    return {"unchanged_arrays_pass": passes(base), "criteria_after_each_change": after, "reported": reported,
            "pass": all(reported.values()) and all(passes(base).values())}


def cross_reader(results):
    big, checks = results["level202-r3000"], {}
    checks["level202_strict_equals_enclosed_births"] = (
        big["seams_by_kind"]["strict"] == EARLIER["level202-r3000"]["strict"])
    checks["level202_charged_at_former_vacancy"] = (
        big["L4_charge_address"]["charged_endpoint_is_the_former_vacancy"]
        == EARLIER["level202-r3000"]["charged_at_former_vacancy"])
    for run in ("level1", "level2"):
        kinds = results[run]["seams_by_kind"]
        checks[f"{run}_services_and_settled_loads"] = (
            [kinds["strict"], kinds["quiet"], kinds["abstained"]]
            == [EARLIER[run][k] for k in ("strict", "quiet", "abstained")]
            and results[run]["settled_loads"] == EARLIER[run]["settled_loads"])
    return {"earlier_readings": EARLIER, "checks": checks, "pass": all(checks.values())}


def compute(archive, runs=tuple(RUNS)):
    tables, table_criteria = law_tables()
    result = {"release": RELEASE, "law_table": tables, "law_table_criteria": table_criteria,
              "inputs": {}, "census": {}, "criteria": {}}
    for run in runs:
        arrays, provenance = load_run(archive, run)
        result["inputs"][run] = provenance
        result["census"][run] = census(**arrays)
        result["criteria"][run] = passes(result["census"][run])
        if run == "level1":
            result["K4_planted_receipts"] = planted(arrays)
        del arrays
    if set(runs) == set(RUNS):
        result["K5_cross_reader"] = cross_reader(result["census"])
        result["all_pre_registered_criteria_pass"] = (
            all(table_criteria.values()) and all(all(v.values()) for v in result["criteria"].values())
            and result["K4_planted_receipts"]["pass"] and result["K5_cross_reader"]["pass"])
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path, default=ARCHIVE)
    parser.add_argument("--verify", action="store_true",
                        help="recompute, compare with receipt.json and write nothing")
    args = parser.parse_args()
    result = json.loads(json.dumps(compute(args.archive)))
    if args.verify:
        if result != json.loads(RECEIPT.read_text()):
            raise SystemExit("The recomputed census differs from receipt.json")
        print("receipt.json reproduced; nothing written")
        return
    RECEIPT.write_text(json.dumps(result, indent=1) + "\n")
    print(json.dumps({k: result[k] for k in ("law_table_criteria", "criteria", "all_pre_registered_criteria_pass")},
                     indent=1))


if __name__ == "__main__":
    main()
