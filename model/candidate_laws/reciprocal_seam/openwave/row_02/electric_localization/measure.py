"""Compare charged formation and later ordinary service on electric Level 202 records."""

import argparse
from collections import Counter
from hashlib import file_digest
import json
from pathlib import Path

import numpy as np


def digest(path):
    with path.open("rb") as reader:
        return file_digest(reader, "sha256").hexdigest()


def require(condition, message):
    if not condition:
        raise ValueError(message)


def readings(folder, manifest=None):
    geometry = json.loads((folder / "geometry.json").read_text())
    receipt = json.loads((folder / "electric-summary.json").read_text())
    owners = geometry["owners"]
    require(geometry["level"] == 202 and receipt["owners"] == owners, "Wrong geometry or observer count")
    require(receipt["release"] == "20261203-electric-seams-v1", "Wrong electric release")
    layout = {
        "rows.u8": ("u1", (owners, 48)), "electric.i8": ("i1", (owners, 8)),
        "neighbors.u32": ("<u4", (owners, 3)), "reverse.u8": ("u1", (owners, 3)),
        "keys.u64": ("<u8", (owners,)), "core-mask.u8": ("u1", (owners,)),
    }
    if manifest is not None:
        registry = json.loads(manifest.read_text())
        require(registry["run"] == "level202-r3000" and registry["release"] == receipt["release"],
                "Run manifest disagrees with the electric receipt")
        require(registry["electric_kernel_sha256"] == receipt["producer_sha256"],
                "Electric manifest and receipt disagree on the producer")
        geometry["producer"] = {"coupled/coupled_run.cpp": registry["native_kernel_sha256"]}
        for name in ("geometry.json", "electric-summary.json"):
            expected = registry["files"][f"level202-r3000/material/{name}"]["sha256"]
            require(digest(folder / name) == expected, f"Bad manifest digest for {name}")
    hashes = {name: digest(folder / name) for name in layout}
    require(all(hashes.get(name) == value for name, value in receipt["input_sha256"].items()),
            "Electric receipt input mismatch")
    require(hashes["electric.i8"] == receipt["electric_sha256"], "Electric data digest mismatch")
    if manifest is not None:
        lookup = {name: entry["sha256"] for path, entry in registry["files"].items()
                  if (name := path.rsplit("/", 1)[-1]) in layout}
        require(lookup == hashes, "Slice manifest digest mismatch")
    data = {name: np.memmap(folder / name, mode="r", dtype=kind, shape=shape)
            for name, (kind, shape) in layout.items()}
    return geometry, receipt, hashes, data


def examine(geometry, receipt, hashes, data):
    rows, flux, graph, reverse, keys, core = (data[name] for name in (
        "rows.u8", "electric.i8", "neighbors.u32", "reverse.u8", "keys.u64", "core-mask.u8"))
    core_owners = int(core.sum())
    require(core_owners == receipt["reported_owners"], "Incomplete core")
    depth = rows[:, 8:14].view("<u2")
    candidates = np.flatnonzero((core == 1) & (rows[:, 2] == 2))
    population, contacts = Counter(), Counter()
    example = None
    for home in candidates:
        birth_slot = int(rows[home, 3])
        require(birth_slot < 3, "Missing formation slot")
        partner = int(graph[home, birth_slot])
        require(partner < len(core), "A certified formation has no partner record")
        if partner <= home or core[partner] == 0:
            continue
        back = int(reverse[home, birth_slot])
        require(graph[partner, back] == home and rows[partner, 3] == back, "Birth lacks reciprocal partner")
        rank = int(depth[home, birth_slot])
        require(0 < rank < 65535 and rank == depth[partner, back], "Birth rank mismatch")
        first = [int(rows[who, 4 + slot]) for who, slot in ((home, birth_slot), (partner, back))]
        require(sorted(first) == [18, 24], "Birth lacks reciprocal double-vacancy receipts")
        require(sorted(flux[[home, partner], 6].tolist()) == [-3, 0], "Birth has no one-unit contrast")
        require(all(rows[who, 1] == 1 for who in (home, partner)), "Birth did not select two singles")
        require(int(flux[home, birth_slot]) == -int(flux[partner, back]), "Wrong reciprocal birth flux")
        require(all(int(flux[who, slot]) == int(flux[who, 6]) - int(flux[who, 5])
                    for who, slot in ((home, birth_slot), (partner, back))), "Birth current differs from charge")
        population["enclosed_births"] += 1
        charged = int(home if flux[home, 6] == -3 else partner)
        neutral = int(partner if charged == home else home)
        charged_slot = birth_slot if charged == home else back
        if flux[charged, charged_slot] < 0:
            population["charged_at_previously_vacant_endpoint"] += 1
        other_contacts = {}
        for role, owner in (("charged", charged), ("neutral", neutral)):
            records = []
            for slot, d in enumerate(depth[owner]):
                if not rank < d < 65535:
                    continue
                peer = int(graph[owner, slot])
                reciprocal = int(reverse[owner, slot])
                word = int(rows[owner, 4 + slot])
                peer_word = int(rows[peer, 4 + reciprocal])
                require(graph[peer, reciprocal] == owner and depth[peer, reciprocal] == d,
                        "Quiet comparison lacks reciprocal receipt")
                require(word >> 4 == peer_word >> 4 == 0 and word & 3 == 1 and (peer_word >> 2) & 3 == 1,
                        "Later service did not read and return the formed single")
                require(flux[owner, slot] == flux[peer, reciprocal] == 0, "Quiet later service wrote flux")
                records.append({"peer_offset": int(keys[peer]), "slot": slot, "reciprocal_slot": reciprocal,
                                "book_depth": int(d), "outward_and_reversed_flux_thirds": [0, 0],
                                "sharp_load": 1})
            if records:
                population[f"{role}_endpoints_with_later_quiet_contact"] += 1
                contacts[role] += len(records)
            if len(records) == 2:
                population[f"{role}_endpoints_with_two_later_quiet_contacts"] += 1
            other_contacts[role] = records
        if all(other_contacts.values()):
            population["births_with_later_quiet_at_both_ends"] += 1
        if all(len(records) == 2 for records in other_contacts.values()):
            population["births_with_two_later_quiet_at_both_ends"] += 1
            if example is None and flux[charged, charged_slot] < 0:
                example = {"charged_offset": int(keys[charged]), "neutral_offset": int(keys[neutral]),
                           "initial_charge_thirds": flux[[charged, neutral], 5].tolist(),
                           "settled_charge_thirds": flux[[charged, neutral], 6].tolist(),
                           "birth_depth": rank,
                           "birth_outward_flux_thirds": [int(flux[charged, charged_slot]),
                                                         -int(flux[charged, charged_slot])],
                           "later_quiet_records": other_contacts}
    return {"seed": receipt["seed"], "shot": receipt["shot"],
            "native_producer_sha256": geometry.get("producer", {}).get("coupled/coupled_run.cpp"),
            "chart": {k: geometry[k] for k in ("address_base", "center", "core_radius", "halo_rings")},
            "source_sha256": hashes, "electric_producer_sha256": receipt["producer_sha256"],
            "core_owners": core_owners, "counts": dict(population),
            "later_quiet_records_by_born_endpoint": dict(contacts),
            "first_whole_charge_on_vacancy_with_two_later_contacts_each": example}


def matched_cores(first, second):
    left, right = first[3], second[3]
    masks = [data["core-mask.u8"].astype(bool) for data in (left, right)]
    for name in ("keys.u64", "rows.u8", "electric.i8"):
        require(np.array_equal(left[name][masks[0]], right[name][masks[1]]), f"Halo changed core {name}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path, nargs="+")
    parser.add_argument("--manifest", type=Path)
    parser.add_argument("--verify", type=Path)
    args = parser.parse_args()
    indexed = [readings(path, args.manifest) for path in args.directory]
    compared = []
    for i, first in enumerate(indexed):
        for second in indexed[i + 1 :]:
            if first[1]["seed"] == second[1]["seed"] and first[1]["shot"] == second[1]["shot"]:
                matched_cores(first, second)
                compared.append(first[1]["seed"])
    result = {"matching_material_and_signed_electric_core_across_halos": compared,
              "runs": [examine(*item) for item in indexed]}
    if args.verify:
        require(result == json.loads(args.verify.read_text()), "Retained results differ from evidence")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
