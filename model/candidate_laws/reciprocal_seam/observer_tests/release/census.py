"""Audit each material observation and any subsequent emit-and-receive path in the registered v3 menu.

Historical replay of the registered December 1 preparation. Its material detector and archive identifiers belong to that acquisition.
"""
from model.candidate_laws.reciprocal_seam_history.source import archived_run_path
from argparse import ArgumentParser
from hashlib import file_digest
import json
from pathlib import Path

import numpy as np


HERE = Path(__file__).resolve().parent
V3 = HERE.parents[1]


def sha(path):
    with path.open("rb") as stream:
        return file_digest(stream, "sha256").hexdigest()


def scan(directory, reference, complete):
    receipt = json.loads(reference.read_text())
    if complete:
        n = receipt["reporting_owners"]
        base = receipt["native_input_provenance"]
        pins = {**base["geometry_sha256"], "rows.u8": base["rows_sha256"]}
    else:
        n = receipt["buffered_owners"]
        pins = receipt["inputs_sha256"]
    used = ["rows.u8", "neighbors.u32", "reverse.u8"]
    if not complete:
        used.extend(["keys.u64", "core-mask.u8"])
    for name in used:
        if sha(directory/name) != pins[name]:
            raise ValueError(f"Unexpected native input digest for {name}")
    rows = np.memmap(directory/"rows.u8", dtype="u1", mode="r", shape=(n, 48))
    peers = np.memmap(directory/"neighbors.u32", dtype="<u4", mode="r", shape=(n, 3))
    reverse = np.memmap(directory/"reverse.u8", dtype="u1", mode="r", shape=(n, 3))
    keys = None if complete else np.memmap(directory/"keys.u64", dtype="<u8", mode="r", shape=(n,))
    mask = None if complete else np.memmap(directory/"core-mask.u8", dtype="u1", mode="r", shape=(n,))
    own, copy, both, partner, at_most_one_strict = 0, 0, 0, 0, 0
    core_copied_by_kind = np.zeros(2, dtype=np.int64)
    inbound_histogram = np.zeros(4, dtype=np.int64)
    max_primary_formations = 0
    all_bookings = all_formed = all_copies = 0
    for start in range(0, n, 1<<18):
        stop = min(start+(1<<18), n)
        r = rows[start:stop]
        is_core = np.ones(len(r), dtype=bool) if mask is None else mask[start:stop] == 1
        acquired = r[:,22] == 1
        inbound = (r[:,37:40] != 255).sum(axis=1)
        all_copies += int(inbound.sum())
        inbound_histogram += np.bincount(inbound[is_core], minlength=4)
        if np.any(inbound > 1) or np.any(acquired & (inbound > 0)):
            raise ValueError("Multiple sibling appointments delivered to or issued by one owner")
        formations = (r[:,4:7] >> 4 == 1).sum(axis=1)
        max_primary_formations = max(max_primary_formations, int(formations.max()))
        if np.any(formations > 1) or np.any((formations == 1) != (r[:,2] == 2)):
            raise ValueError("Primary endpoint formed a second pair or its material kind disagrees")
        at_most_one_strict += int((is_core & (formations == 1)).sum())
        own += int((is_core & acquired).sum())
        both += int((is_core & acquired & (inbound > 0)).sum())
        partner += int((is_core & (r[:,45] != 255)).sum())
        copies = r[is_core,37:40]
        core_copied_by_kind += [int(np.count_nonzero((copies & 0xfc) == k)) for k in (8,16)]
        copy += int(np.count_nonzero(copies != 255))

        positions = np.flatnonzero(acquired)
        source = start+positions
        slot = r[positions,23]
        if np.any(slot >= 3):
            raise ValueError("Booked comparison lacks a destination")
        receiver = peers[source,slot]
        back = reverse[source,slot]
        if np.any(receiver >= n) or np.any(back >= 3) or np.any(peers[receiver,back] != source):
            raise ValueError("Booked instrument uses a nonreciprocal port")
        source_key = source.astype("<u8") if keys is None else keys[source]
        receiver_key = receiver.astype("<u8") if keys is None else keys[receiver]
        if np.any(source_key//4 != receiver_key//4):
            raise ValueError("Booked route crossed into a second sibling family")
        kin = r[positions,2]
        if np.any((kin != 1) & (kin != 2)):
            raise ValueError("Booked comparison has an unexpected material kind")
        formed = kin == 2
        sraw = np.where(formed, r[positions,35]&1, r[positions,31])
        scorr = np.where(formed, r[positions,36]&1, r[positions,32])
        copied = np.where(formed,16,8) | (sraw << 1) | scorr
        if np.any(rows[receiver,37+back] != copied):
            raise ValueError("Incoming detector bit differs from its sole booked sender")
        pair_source = source[formed]
        pair_rows = r[positions[formed]]
        held = peers[pair_source,pair_rows[:,3]]
        if (np.any(held >= n) or np.any(rows[held,45] != (pair_rows[:,34]//4))
                or np.any(rows[held,46] != ((pair_rows[:,35]>>1)&1) | ((pair_rows[:,36]>>1)<<1))):
            raise ValueError("Passive partner read differs from the booked pair read")
        all_bookings += len(positions)
        all_formed += int(formed.sum())
    if all_bookings != all_copies or copy != int(core_copied_by_kind.sum()) or inbound_histogram.sum() != receipt["reporting_owners"]:
        raise ValueError("Complete receiver inventory differs from native bookings")
    return {
        "level": receipt["level"], "buffered_native_rows_examined": n, "reporting_owners": receipt["reporting_owners"],
        "reporting_terminal_appointments": own, "reporting_received_copies": copy,
        "reporting_incoming_copy_count_histogram_zero_one_two_three": inbound_histogram.tolist(),
        "reporting_received_copies_held_stock_then_formed_pair": core_copied_by_kind.tolist(),
        "reporting_owners_with_own_appointment_and_incoming_copy": both,
        "reporting_passive_partner_axis_and_result": partner,
        "reporting_owners_with_a_strict_primary_formation": at_most_one_strict,
        "maximum_strict_primary_formations_per_native_owner": max_primary_formations,
        "all_buffered_source_to_sibling_copies_verified": all_bookings,
        "all_buffered_original_pair_partner_readouts_verified": all_formed,
        "material_inputs_sha256": {name:pins[name] for name in used},
        "selected_journal_last_productive_version": receipt["last_exact_version"],
    }


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("level10", type=Path)
    cli.add_argument("level202", type=Path)
    cli.add_argument("--output", type=Path, default=HERE/"results.json")
    args = cli.parse_args()
    records = [scan(args.level10, archived_run_path("level10-observer0.json"), True),
               scan(args.level202, archived_run_path("level202-r3000/level202-central.json"), False)]
    report = {"release":"20261201-versioned-v3", "material_base":"20261201-coupled-v2", "boards": records}
    args.output.write_text(json.dumps(report, indent=2)+"\n")
    print([(r["level"], r["reporting_terminal_appointments"], r["reporting_received_copies"]) for r in records])
