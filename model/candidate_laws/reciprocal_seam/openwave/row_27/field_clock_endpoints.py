"""Read the booked hands at the owners of the registered Level 202 field chart."""

import argparse
from contextlib import ExitStack
from hashlib import sha256
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
WIRING = HERE.parent / "row_30/collective-wiring.json"
RESULT = HERE / "field-clock-endpoints.json"


def compare(run_directory):
    wiring = json.loads(WIRING.read_bytes())
    manifest_bytes = (run_directory / "manifest.json").read_bytes()
    digest = sha256(manifest_bytes).hexdigest()
    manifest = json.loads(manifest_bytes)
    run = manifest["run"]
    if (run != wiring["run"] or digest != wiring["manifestSHA256"]
            or manifest["release"] != "20261203-electric-seams-v1"):
        raise ValueError("The run does not match the registered field chart")
    owners = {}
    for edge in wiring["edges"]:
        for address, index in zip((edge["a"], edge["b"]), edge["archiveRows"], strict=True):
            if owners.setdefault(address, index) != index:
                raise ValueError("Inconsistent native row in the registered wiring")

    with ExitStack() as stack:
        def open_file(name):
            path = run_directory / "material" / name
            receipt = manifest["files"][f"{run}/material/{name}"]
            if path.stat().st_size != receipt["bytes"]:
                raise ValueError(f"Archive size differs for {name}")
            return stack.enter_context(path.open("rb"))

        keys, rows, core, peers = map(
            open_file, ("keys.u64", "rows.u8", "core-mask.u8", "neighbors.u32")
        )

        def read(file, index, width):
            file.seek(index * width)
            value = file.read(width)
            if len(value) != width:
                raise ValueError(f"Short read of native row {index}")
            return value

        def little(value):
            return int.from_bytes(value, "little")

        records = []
        for address, index in sorted(owners.items()):
            if little(read(keys, index, 8)) != address or read(core, index, 1) != b"\x01":
                raise ValueError(f"Expected reporting owner {address} at row {index}")
            row = read(rows, index, 48)
            acquired = row[22] == 1
            record = {
                "address": address,
                "archive_row": index,
                "settled_load": row[1],
                "terminal_status": row[22],
                "incoming_comparison_slots": [i for i in range(3) if row[37 + i] != 255],
                "native_row_hex": row.hex(),
            }
            if acquired:
                slot = row[23]
                if slot not in range(3):
                    raise ValueError(f"Missing booking slot at {address}")
                peer = little(read(peers, index, 12)[4 * slot:4 * (slot + 1)])
                record["booked_hand"] = {
                    "peer_address": little(read(keys, peer, 8)),
                    "chart": row[24],
                    "trial": row[29],
                    "clock_quadratures": row[33],
                    "exposures_pi_over_6": [little(row[40:42]), little(row[42:44])],
                }
            records.append(record)
    return {
        "release": manifest["release"],
        "run": run,
        "manifest_sha256": digest,
        "wiring_sha256": sha256(WIRING.read_bytes()).hexdigest(),
        "birth_edge": [wiring["source"][end] for end in ("a", "b")],
        "work_receiver": wiring["center"],
        "owners_with_booked_hand": sum("booked_hand" in row for row in records),
        "owners_with_incoming_copy": sum(bool(row["incoming_comparison_slots"]) for row in records),
        "records": records,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run_directory", type=Path)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    result = compare(args.run_directory)
    if args.verify and result != json.loads(RESULT.read_bytes()):
        raise SystemExit("Clock endpoint records differ from the deposit")
    print(json.dumps(result, indent=2))
