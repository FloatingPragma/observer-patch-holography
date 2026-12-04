"""OW-28: charge-balanced copied inputs are not the horizon capacity."""
import argparse
from decimal import Decimal as D, localcontext
from hashlib import sha256
from itertools import permutations
from pathlib import Path
from tempfile import TemporaryDirectory
import json

from model.cosmology import PI, PIXEL_AREA, postdictions
from model.candidate_laws.reciprocal_seam import RELEASE
from model.candidate_laws.reciprocal_seam.engine import native_inputs, observer_journal
from model.candidate_laws.reciprocal_seam.experiments.neutral_current.native_preparation import (
    NativePreparation, build_table,
)

ROOT = Path(__file__).resolve().parent
MOUNT = Path("/Volumes/My Passport/OPH Universes/Reciprocal Seam/20261203-electric-seams-v1/observations")
R7904 = "c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac"
WORDS = tuple(sorted(set(permutations((0, 1, 1, 1, 2)))))
CHARGE = (0, 1, -3)  # The commissioned load overrides use colour basis 1.


def need(ok, message):
    if not ok:
        raise ValueError(message)


def native(table, scratch):
    # Select wiring with the untouched preparation before inserting any code.
    reader = NativePreparation(scratch, table, level=1, seed=0, release=RELEASE)
    for seed in range(256):
        reader.seed = seed
        ports, base = native_inputs(reader.graph, reader.reverse, reader.run({}))
        original = observer_journal(ports, base, 0)
        acquired = 1 + sum(len(d["readings"]) for v in original["versions"] for d in v["deliveries"])
        if acquired == len(ports):
            break
    else:
        raise ValueError("No connected seed in declared Level 1 interval")
    need(len(ports) == 80, "Wrong pilot")
    groups = tuple(tuple(range(j, j + 5)) for j in range(0, len(ports), 5))
    # All words in the first group while the other groups carry word zero,
    # then four simultaneous cross-group controls, not exhaustive product trials.
    tags = [(i,) + (0,)*(len(groups)-1) for i in range(20)]
    tags += [tuple((i*(g+1)+g) % 20 for g in range(len(groups))) for i in range(1,5)]
    held = []
    for word_ids in tags:
        assigned = tuple(x for i in word_ids for x in WORDS[i])
        rows = reader.run({k: (v, -1, -1, -1) for k, v in enumerate(assigned)})
        this_ports, loads = native_inputs(reader.graph, reader.reverse, rows)
        need(this_ports == ports, "Encoder changed enrollment")
        need(sum(loads) == len(ports) and sum(CHARGE[x] for x in loads) == 0, "Changed load or prepared charge")
        received = observer_journal(ports, loads, 0)
        rf = {0: received["initial_load"]}
        for r in received["versions"]:
            for delivery in r["deliveries"]:
                for home, value in delivery["readings"]:
                    need(home not in rf, "Duplicated addressed value")
                    rf[home] = value
        recovered = [WORDS.index(tuple(rf[h] for h in g)) for g in groups]
        need(tuple(recovered) == word_ids, "Wrong sealed message")
        held.append({"sent_and_read_word_ids": recovered, "seal_version": received["seal_version"],
                     "native_rows_sha256": sha256(rows.tobytes()).hexdigest()})
    return {"native_observer": 0, "level": 1, "connected_seed": seed, "mutually_enrolled_seams": sum(map(len, ports))//2,
            "native_kernel_sha256": reader.kernel_hash, "relative_flux_reference": True,
            "groups_of_five": groups, "exact_roundtrips": held}


def report(archive, lab):
    manifest = (archive / "level202-r7904/manifest.json").read_bytes()
    need(sha256(manifest).hexdigest() == R7904 and json.loads(manifest)["release"] == RELEASE,
         "Wrong registered Level 202 archive")
    need(len(WORDS) == 20 and all(sum(w) == 5 and sum(CHARGE[x] for x in w) == 0 for w in WORDS),
         "Bad fixed-histogram alphabet")
    # ln20 = 4 ln2 + ln(5/4) >= 4*(1-1/2)+(1-4/5)=11/5.
    # Even this rational lower bound is enough to exclude the identification.
    with localcontext() as ctx:
        ctx.prec = 55
        cells = 20 * 4**202
        load_code_nats = D(20).ln()/5
        proposed_nats = PIXEL_AREA/4
        need(D(11)/25 > proposed_nats, "Rational exclusion failed")
        vacuum = postdictions(matter_fraction=None)["conditional_vacuum"]
        hstep = (PI / (proposed_nats*cells)).sqrt()
        return {"release": RELEASE, "level202_manifest_sha256": R7904,
                "bounded_current_law_replay": lab, "assigned_copy_interface": {
                  "condition": "Complete connected all-offered graph and freely prepared sharp loads; not a claim about occurrence at Level 202 under one seeded archive or any common physical horizon field.",
                  "cells": str(cells), "five_station_groups": str(cells//5),
                  "fixed_histogram_words_per_group": len(WORDS),
                  "copied_lower_bound_nats_per_cell": str(load_code_nats),
                  "quarter_area_nats_per_cell": str(proposed_nats),
                  "copied_lower_bound_over_quarter_area": str(load_code_nats / proposed_nats)},
                "conditional_same_horizon": {"capacity_nats": str(proposed_nats*cells),
                  "Lambda_times_lP_squared": str(vacuum["Lambda_lP2"]),
                  "Lambda_m_minus_2": str(vacuum["Lambda_m_minus_2"]),
                  "H_Lambda_times_tP": str(hstep),
                  "vacuum_acceleration_s_minus_2": str(vacuum["vacuum_acceleration_per_second2"])}}


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--archive", type=Path, default=MOUNT)
    p.add_argument("--table", type=Path)
    out = p.add_mutually_exclusive_group()
    out.add_argument("--verify", action="store_true")
    out.add_argument("--write", action="store_true")
    a = p.parse_args()
    with TemporaryDirectory(prefix="ow28-copy-") as tmp:
        work = Path(tmp)
        result = report(a.archive, native(a.table or build_table(work), work))
    payload = json.dumps(result, indent=2, sort_keys=True) + "\n"
    if a.verify:
        need(payload == (ROOT/"results.json").read_text(), "Receipt changed")
        print("Verified current Level 1 native readbacks, fixed-Level 202 arithmetic and archive manifest.")
    elif a.write:
        (ROOT/"results.json").write_text(payload)
    else:
        print(payload, end="")
