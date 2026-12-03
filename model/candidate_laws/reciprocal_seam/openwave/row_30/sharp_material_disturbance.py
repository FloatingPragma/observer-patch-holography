"""Verify the ordinary four-handoff response to removing one initial load.

Run without arguments to replay the committed projection. Pass --run DIR to
independently read a release manifest and the few corresponding material rows.
"""
import argparse
import hashlib
import json
import struct
from contextlib import ExitStack
from functools import cache
from pathlib import Path


HERE = Path(__file__).resolve().parent
RECEIPT = HERE / "sharp-material-disturbance.json"
SOURCE = 1597171854
RELEASE = "20261203-electric-seams-v1"
MANIFESTS = {
    "level202-r3000": "4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47",
    "level202-r7904": "c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac",
}
FORMATS = {"keys.u64": "<Q", "neighbors.u32": "<3I", "reverse.u8": "3B",
           "rows.u8": "48B", "electric.i8": "8b", "core-mask.u8": "B"}


def require(condition, message):
    if not condition:
        raise ValueError(message)


def project(directory, material=None):
    raw_manifest = (directory / "manifest.json").read_bytes()
    manifest = json.loads(raw_manifest)
    run = manifest["run"]
    require(manifest["release"] == RELEASE and
            hashlib.sha256(raw_manifest).hexdigest() == MANIFESTS[run], "Wrong acquisition")
    cells = {}
    with ExitStack() as stack:
        handles = {}
        for name in FORMATS:
            path = (material or directory / "material") / name
            require(path.stat().st_size == manifest["files"][f"{run}/material/{name}"]["bytes"],
                    f"Incomplete native input: {name}")
            handles[name] = stack.enter_context(path.open("rb"))

        def read(name, index):
            fmt = FORMATS[name]
            length = struct.calcsize(fmt)
            handles[name].seek(index * length)
            return struct.unpack(fmt, handles[name].read(length))

        def lookup(offset):
            low, high = 0, manifest["owners"]
            while low < high:
                mid = (low + high) // 2
                if read("keys.u64", mid)[0] < offset:
                    low = mid + 1
                else:
                    high = mid
            require(low < manifest["owners"] and read("keys.u64", low)[0] == offset,
                    "Unknown native address")
            return low

        @cache
        def cell(offset):
            i = lookup(offset)
            require(read("core-mask.u8", i) == (1,), "Outside certified core")
            data = {"material_hex": bytes(read("rows.u8", i)).hex(),
                    "electric_hex": struct.pack("8b", *read("electric.i8", i)).hex(),
                    "neighbors": [read("keys.u64", j)[0] for j in read("neighbors.u32", i)],
                    "reverse": list(read("reverse.u8", i))}
            cells[str(offset)] = data
            return data

        observed = replay(cell)
    return {"release": RELEASE, "run": run, "manifest_sha256": MANIFESTS[run],
            "manifest_url": f"https://dovybzrnzxfo1.cloudfront.net/local-replays/joined-law/{RELEASE}/observations/{run}/manifest.json",
            "acquisition": "The sham loads, electric flux and service ranks are paired production records. "
                           "The vacancy intervention is an exact counterfactual replay at the same ranks.",
            "source_offset": SOURCE, "sham_initial_load": 1, "changed_initial_load": 0,
            "cells": cells, "readings": observed}


def replay(cell):
    def repair(a, b):
        return [1, 1] if abs(a - b) == 2 else [a, b]

    require(bytes.fromhex(cell(SOURCE)["material_hex"])[0] == 1, "Wrong preparation")
    home, rank = SOURCE, 0
    readings = []
    while True:
        at = cell(home)
        row = bytes.fromhex(at["material_hex"])
        electric = struct.unpack("8b", bytes.fromhex(at["electric_hex"]))
        pending = []
        for slot, peer in enumerate(at["neighbors"]):
            back = at["reverse"][slot]
            far = cell(peer)
            paired = bytes.fromhex(far["material_hex"])
            require(far["neighbors"][back] == home and far["reverse"][back] == slot,
                    "A different observer supplied the reciprocal receipt")
            word = row[4 + slot]
            a, b, kind = word & 3, (word >> 2) & 3, word >> 4
            stamp = struct.unpack_from("<H", row, 8 + 2 * slot)[0]
            require(paired[4 + back] == 16 * kind + 4 * a + b and
                    stamp == struct.unpack_from("<H", paired, 8 + 2 * back)[0],
                    "The two service words or ranks disagree")
            enrolled = bool(row[7] & (1 << slot) and paired[7] & (1 << back))
            require(enrolled == (stamp > 0) and enrolled == (kind != 3), "Enrollment mismatch")
            if not enrolled:
                continue
            require(kind == int(abs(a - b) == 2), "Wrong sharp guard")
            flux = electric[slot]
            require(flux == -struct.unpack("8b", bytes.fromhex(far["electric_hex"]))[back],
                    "Electric readback is not reciprocal")
            if stamp > rank:
                pending.append((stamp, peer, a, b, flux))
        if not pending:
            return readings
        require(len({event[0] for event in pending}) == len(pending), "Simultaneous incident services")
        rank, peer, a, b, flux = min(pending)
        require(a > 0, "Cannot remove a load from a vacancy")
        sham, changed = repair(a, b), repair(a - 1, b)
        delta = [x - y for x, y in zip(changed, sham)]
        require(delta in ([-1, 0], [0, -1]), "Missing or duplicated load difference")
        readings.append({"rank": rank, "holder_before": home, "peer": peer,
                         "sham_before": [a, b], "changed_before": [a - 1, b],
                         "sham_after": sham, "changed_after": changed,
                         "archived_sham_flux_thirds": flux})
        if delta[1] == -1:
            home = peer


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run", type=Path, help="Native release run directory with material files")
    parser.add_argument("--material", type=Path, help="Separate material cache for the same run")
    parser.add_argument("--emit", action="store_true", help="Print the independently read projection")
    args = parser.parse_args()
    if args.material is not None and args.run is None:
        parser.error("--material needs the corresponding --run manifest")
    if args.emit:
        if args.run is None:
            parser.error("--emit needs --run")
        print(json.dumps(project(args.run, args.material), indent=2))
    else:
        receipt = json.loads(RECEIPT.read_bytes())
        require(receipt["manifest_sha256"] == MANIFESTS[receipt["run"]], "Unknown manifest identity")
        data = project(args.run, args.material)["cells"] if args.run else receipt["cells"]
        require(data == receipt["cells"], "Projected native words or geometry changed")
        readings = replay(lambda address: data[str(address)])
        require(readings == receipt["readings"], "Receiver records differ")
        require([row["rank"] for row in readings if row["sham_after"][1] != row["changed_after"][1]]
                == [8, 16, 21, 22] and readings[-1]["rank"] == 25, "Four-handoff witness differs")
        print("Verified four ordinary handoffs and the rank-25 receiving comparison.")
