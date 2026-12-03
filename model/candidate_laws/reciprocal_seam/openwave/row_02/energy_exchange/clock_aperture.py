"""Read the native clock coverage of the charged echo rim and staged contact."""

import argparse
from hashlib import sha256
import json
from pathlib import Path
import struct

import numpy as np

from ....electric_archive import WIDTH as ELECTRIC_WIDTH


HERE = Path(__file__).resolve().parent
RELEASE = "20261203-electric-seams-v1"
STAGED_SOURCE_SHA256 = "5af5bdddec69a775663aff3e461263326f771ec0392ecb940d13fa6989dc4fbb"
RUNS = {
    "level202-r2582": "51ae4864b4f0fc8c6ad85a5cbd39d03dea83904c1167f4027500914d001621f1",
    "level202-r3000": "4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47",
    "level202-r7904": "c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac",
}


def aperture(archive, run, manifest_sha, rim, *, staged=None):
    manifest_bytes = (archive / run / "manifest.json").read_bytes()
    manifest = json.loads(manifest_bytes)
    if sha256(manifest_bytes).hexdigest() != manifest_sha or manifest["release"] != RELEASE:
        raise ValueError(f"Different registered acquisition for {run}")

    names = ("keys.u64", "rows.u8", "core-mask.u8", "neighbors.u32")
    if staged is not None:
        names += ("electric.i8",)
    receipts = json.loads((archive.parent / "verification.json").read_bytes())["files"]
    material = archive / run / "material"
    for name in names:
        key = f"{run}/material/{name}"
        spec = manifest["files"][key]
        if receipts[key] != {k: spec[k] for k in ("bytes", "sha256")} or (material / name).stat().st_size != spec["bytes"]:
            raise ValueError(f"File differs from the verified external archive: {key}")

    keys = np.memmap(material / "keys.u64", mode="r", dtype="<u8")
    rows = np.memmap(material / "rows.u8", mode="r", dtype="u1").reshape(-1, 48)
    core = np.memmap(material / "core-mask.u8", mode="r", dtype="u1")
    peers = np.memmap(material / "neighbors.u32", mode="r", dtype="<u4").reshape(-1, 3)
    expected = np.asarray(rim, dtype="<u8")
    indices = np.searchsorted(keys, expected)
    if np.any(indices >= len(keys)) or not np.array_equal(keys[indices], expected) or np.any(core[indices] != 1):
        raise ValueError(f"The named stations are outside the verified reporting cut: {run}")

    def clock_record(index):
        row = rows[index].tobytes()
        return {
            "offset": int(keys[index]),
            "native_storage_row": int(index),
            "status_byte": row[22],
            "clock_quadrature_byte": row[33],
            "exposure_words": list(struct.unpack_from("<2H", row, 40)),
        }

    def booked_clock_record(index):
        slot = int(rows[index, 23])
        if slot not in range(3) or peers[index, slot] >= len(keys):
            raise ValueError(f"Invalid receiver for the acquired clock in {run}")
        return {
            **clock_record(index),
            "trial": int(rows[index, 29]),
            "booked_receiver_offset": int(keys[peers[index, slot]]),
        }

    record = {
        "run": run,
        "manifest_sha256": manifest_sha,
        "material_sha256": manifest["files"][f"{run}/material/rows.u8"]["sha256"],
    }
    if staged is None:
        record["rim_records"] = [clock_record(index) for index in indices]
    else:
        indexed = dict(zip(rim, indices, strict=True))
        source = staged["candidate"]
        receiver = staged["vacant_receiver"]
        partner = staged["original_held_partner"]
        electric = np.memmap(material / "electric.i8", mode="r", dtype="i1").reshape(-1, ELECTRIC_WIDTH)
        record["electric_sha256"] = manifest["files"][f"{run}/material/electric.i8"]["sha256"]
        for owner, charge in ((source, -3), (receiver, 0), (partner, 0)):
            if electric[indexed[owner], 6] != charge:
                raise ValueError(f"Different settled sharp charge at {owner} in {run}")
        primary_contacts = {}
        for label, peer, depth, kind, loads in (
            ("formation", partner, staged["formation_rank"], 1, [2, 0]),
            ("staged_service", receiver, staged["service_rank"], 0, staged["sharp_input_candidate_then_receiver"]),
        ):
            ends = []
            for owner, other in ((source, peer), (peer, source)):
                index = indexed[owner]
                slots = np.flatnonzero(peers[index] == indexed[other])
                if len(slots) != 1:
                    raise ValueError(f"Missing reciprocal primary peer for {label} in {run}")
                slot = int(slots[0])
                row = rows[index].tobytes()
                word = row[4 + slot]
                rank = struct.unpack_from("<H", row, 8 + 2 * slot)[0]
                expected_loads = loads if owner == source else loads[::-1]
                flux = int(electric[index, slot])
                if (rank != depth or word >> 4 != kind
                        or [word & 3, (word >> 2) & 3] != expected_loads or flux != 0):
                    raise ValueError(f"Different primary comparison for {label} in {run}")
                ends.append({"offset": owner, "slot": slot, "gateway_word": word,
                             "gateway_depth": rank, "home_loads": list(row[:2]),
                             "settled_charge_thirds": int(electric[index, 6]),
                             "outward_flux_change_thirds": flux})
            primary_contacts[label] = ends
        station_clocks = [booked_clock_record(index) if rows[index, 22] == 1 else clock_record(index)
                          for index in indices]
        record["primary_contacts"] = primary_contacts
        record["station_clock_records"] = station_clocks
        record["acquired_clocks_on_staged_service"] = [
            item for item in station_clocks
            if {item["offset"], item.get("booked_receiver_offset")} == {source, receiver}
        ]

    outside = np.setdiff1d(peers[indices].ravel(), indices)
    outside = outside[outside < len(keys)]
    record["adjacent_acquired_clock_controls"] = [
        booked_clock_record(index) for index in outside[rows[outside, 22] == 1]
    ]
    return record


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path, help="verified external observations directory")
    parser.add_argument("--staged", action="store_true", help="check the same-tag staged weak/vacancy contact")
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    staged = None
    if args.staged:
        earlier = (HERE.parent / "staged-motion.json").read_bytes()
        if sha256(earlier).hexdigest() != STAGED_SOURCE_SHA256:
            raise ValueError("Different earlier staging source")
        staged = json.loads(earlier)
        stations = sorted(staged[key] for key in ("candidate", "vacant_receiver", "original_held_partner"))
        path = HERE / "staged-clock-aperture.json"
    else:
        stations = json.loads((HERE / "charge-echo.json").read_bytes())["rim"]
        path = HERE / "observer-clock-aperture.json"
    record = {
        "release": RELEASE,
        "clock_units": "booked raw and corrected exposures in pi/6 units",
        "unacquired": {"clock_quadrature_byte": 255, "exposure_words": [65535, 65535]},
    }
    if staged is not None:
        record["earlier_staging_fixture"] = {"release": staged["release"], "sha256": STAGED_SOURCE_SHA256}
        record["sharp_electric_scope"] = "matched sharp electric cohort; primary flux is the change from preparation"
    record["runs"] = [aperture(args.archive, name, digest, stations, staged=staged)
                      for name, digest in RUNS.items()]
    if args.verify:
        if record != json.loads(path.read_bytes()):
            raise ValueError("Clock coverage differs from the archived observer comparison")
        if args.staged:
            print("Verified the same-tag staged contact and its clock coverage in three final-law cuts.")
        else:
            print("Verified clock coverage on the six charged echo stations in three final-law cuts.")
    else:
        print(json.dumps(record, indent=2))


if __name__ == "__main__":
    main()
