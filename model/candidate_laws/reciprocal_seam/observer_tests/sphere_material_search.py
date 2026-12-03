"""Count observed terminal material outcomes on a complete sphere and retain the input acquisition identity."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np


def scan(folder):
    provenance = json.loads((folder / "base_provenance.json").read_text())
    producer = provenance["kernel_sha256"]
    if producer == "18e3153e4cdb4ee1e436a6807e6e43aa17cc34e5f7e7bee6fe30abab2518ebc1":
        release = "20261203-electric-seams-v1"
        if provenance.get("release") != release:
            raise ValueError("Electric material production lacks its registered release")
    elif producer == "c2751a6c879fdcdd7e0c413db530b22a21475b14330233f9d540716eaeb470b1":
        release = "20261201-versioned-v3"
    else:
        raise ValueError("Unregistered sphere material detector producer")
    count = provenance["owners"]
    if count != 20*4**provenance["level"]:
        raise ValueError("Expected a complete native sphere")
    for name, expected in [("rows.u8",provenance["rows_sha256"]),
                           ("neighbors.u32",provenance["geometry_sha256"]["neighbors.u32"]),
                           ("reverse.u8",provenance["geometry_sha256"]["reverse.u8"])]:
        with (folder/name).open("rb") as f:
            if hashlib.file_digest(f,"sha256").hexdigest() != expected:
                raise ValueError(f"Unverified input {name}")
    rows = np.memmap(folder/"rows.u8", mode="r", dtype="u1", shape=(count,48))
    peers = np.memmap(folder/"neighbors.u32", mode="r", dtype="<u4", shape=(count,3))
    reverse = np.memmap(folder/"reverse.u8", mode="r", dtype="u1", shape=(count,3))
    totals = dict.fromkeys(("material_appointments","incoming_detector_copies","receivers_also_emitting",
                            "reference_stock_appointments","formed_pair_appointments","formed_with_independent_held_code_bits",
                            "original_halves_at_third_observers","third_corrected_active_Z","third_corrected_active_Z_lower",
                            "third_idle_ZZ","third_idle_ZZ_opposite","third_idle_ZZ_lower","all_idle_ZZ","all_idle_ZZ_opposite"),0)
    first = None
    for start in range(0,count,500_000):
        r = rows[start:start+500_000]
        if np.any(r[:,47] != 1):
            raise ValueError("Open boundary on complete sphere")
        booked = r[:,22] == 1
        incoming = (r[:,37:40] != 255).sum(axis=1)
        totals["material_appointments"] += int(booked.sum())
        totals["incoming_detector_copies"] += int(incoming.sum())
        totals["receivers_also_emitting"] += int((booked & (incoming > 0)).sum())
        totals["reference_stock_appointments"] += int((booked & (r[:,2] == 1)).sum())
        idx = np.flatnonzero(booked & (r[:,2] == 2))
        formed = r[idx]
        src = idx + start
        if np.any(formed[:,23] >= 3) or np.any(formed[:,3] >= 3):
            raise ValueError("Formed stock missing a destination or partner")
        rx = peers[src,formed[:,23]]
        slot = reverse[src,formed[:,23]]
        partner = peers[src,formed[:,3]]
        if not np.array_equal(peers[rx,slot],src):
            raise ValueError("Route failed reciprocity check")
        raw, corrected = formed[:,35], formed[:,36]
        if not (np.array_equal(rows[rx,37+slot],16 | ((raw & 1)<<1) | (corrected & 1))
                and np.array_equal(rows[partner,45],formed[:,34] >> 2)
                and np.array_equal(rows[partner,46],(raw >> 1) | ((corrected >> 1)<<1))):
            raise ValueError("Recorded receiver or partner comparison disagrees")
        third = rx != partner
        z = (formed[:,34] & 3) == 2
        lower = (corrected & 1) == 0
        zz = (formed[:,29] == 0) & (formed[:,34] == 10)
        opposite = (corrected == 1) | (corrected == 2)
        totals["formed_pair_appointments"] += len(idx)
        totals["formed_with_independent_held_code_bits"] += int(((formed[:,31:33] <= 1).all(axis=1)).sum())
        for key, selected in (("original_halves_at_third_observers",third),("third_corrected_active_Z",third & z),
                              ("third_corrected_active_Z_lower",third & z & lower),("third_idle_ZZ",third & zz),
                              ("third_idle_ZZ_opposite",third & zz & opposite),("third_idle_ZZ_lower",third & zz & lower),
                              ("all_idle_ZZ",zz),("all_idle_ZZ_opposite",zz & opposite)):
            totals[key] += int(selected.sum())
        selection = np.flatnonzero(third & zz & lower)
        if first is None and len(selection):
            i = selection[0]
            first = {"source":int(src[i]),"receiving_observer":int(rx[i]),"original_partner":int(partner[i]),
                     "slot":int(slot[i]),"actual_incoming_byte":int(rows[rx[i],37+slot[i]]),
                     "raw_joint_bits":int(raw[i]),"corrected_joint_bits":int(corrected[i])}
    if (totals["material_appointments"] != totals["incoming_detector_copies"]
            or totals["reference_stock_appointments"] + totals["formed_pair_appointments"] != totals["material_appointments"]):
        raise ValueError("Incomplete material class or reception census")
    return {"release":release,"level":provenance["level"],"seed":provenance["seed"],
            "reporting_observers":count,"material_sha256":provenance["rows_sha256"],
            "geometry_sha256":provenance["geometry_sha256"],"measured":totals,
            "first_idle_lower_third_receiver_in_source_order":first,
            "coverage":"Every native reporting observer. A formed-stock Z outcome is a weak-component measurement. The copied bit, correlated original partner and chart are checked on the same preparation."}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("material_folder",type=Path)
    parser.add_argument("output",type=Path)
    args = parser.parse_args()
    args.output.write_text(json.dumps(scan(args.material_folder),indent=2)+"\n")
