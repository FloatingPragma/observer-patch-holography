"""Acquire the sharp electric cohort of a native Reciprocal Seam settlement."""
import argparse
from hashlib import file_digest
import json
import os
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

from .electric import CHARGE_THIRDS
from . import RELEASE

SOURCE = Path(__file__).with_name("coupled") / "electric_run.cpp"
SCHEMA = "oph.reciprocal-seam.electric.v1"
WIDTH = 8
ABSENT = -128


def digest(path):
    with path.open("rb") as reader:
        return file_digest(reader, "sha256").hexdigest()


def compile_reader(output):
    args = ["c++", "-O3", "-std=c++17", SOURCE, "-o", output]
    if sys.platform != "darwin":
        args.append("-lcrypto")
    subprocess.run(args, check=True)


def acquire(folder, seed, shot=0, *, geometry=None):
    """Write one matched sharp electric read, retaining shared opposite signs."""
    import fcntl

    folder = Path(folder)
    geometry = Path(geometry) if geometry is not None else folder
    if not (0 <= seed < 2**64 and 0 <= shot < 2**64):
        raise ValueError("The electric preparation seed and shot must fit uint64")
    summary = json.loads((folder / "summary.json").read_bytes())
    if summary["seed"] != seed or not summary.get("terminal_reader", "").startswith("matter-only, unread electric links"):
        raise ValueError("Electric release requires the native flux-traced material run with the same seed")
    owners = summary["owners_including_halo"]
    keys = geometry / "keys.u64"
    out = folder / "electric.i8"
    receipt = folder / "electric-summary.json"
    fd = os.open(folder, os.O_RDONLY)
    try:
        fcntl.flock(fd, fcntl.LOCK_EX)
        source_hash = digest(SOURCE)
        geometry_paths = {k: geometry / k for k in ("neighbors.u32", "reverse.u8")}
        if keys.exists():
            geometry_paths["keys.u64"] = keys
        inputs = {name: digest(path) for name, path in geometry_paths.items()}
        inputs["rows.u8"] = digest(folder / "rows.u8")
        if receipt.exists():
            prior = json.loads(receipt.read_bytes())
            if (prior.get("schema") != SCHEMA or prior.get("release") != RELEASE
                    or prior.get("owners") != owners or prior.get("reported_owners") != summary["reported_owners"]
                    or prior.get("charge_thirds") != list(CHARGE_THIRDS) or prior.get("record_bytes") != WIDTH
                    or prior.get("seed") != seed or prior.get("shot") != shot
                    or prior.get("input_sha256") != inputs or prior.get("producer_sha256") != source_hash
                    or out.stat().st_size != WIDTH * owners or digest(out) != prior["electric_sha256"]):
                raise ValueError("Existing electric receipt disagrees with the requested preparation or files")
            return prior
        with TemporaryDirectory(prefix="electric-cohort-", dir=folder) as tmp:
            work = Path(tmp)
            for name, path in {**geometry_paths, "rows.u8": folder / "rows.u8"}.items():
                (work / name).symlink_to(path.resolve())
            executable = work / "electric_run"
            compile_reader(executable)
            charges = work / "charges.bin"
            charges.write_bytes(bytes(q & 255 for q in CHARGE_THIRDS))
            raw = work / "electric.i8"
            run = subprocess.run([executable, work, str(owners), keys.resolve() if keys.exists() else "implicit",
                                  str(seed), str(shot), charges, raw], capture_output=True, text=True)
            if run.returncode:
                raise RuntimeError(run.stderr.strip() or "Electric cohort acquisition failed")
            counts = json.loads(run.stdout)
            for attribute in ("strict", "quiet", "abstained"):
                if counts[attribute + "_seams"] != summary[attribute + "_all_owners"]:
                    raise ValueError("Material and electric comparison totals disagree")
            if raw.stat().st_size != WIDTH * owners or counts["booked_swaps"] < summary["core_probe_status_counts"][1]:
                raise ValueError("Incomplete electric owner or terminal booking records")
            report = {
                "schema": SCHEMA, "release": RELEASE, "owners": owners, "reported_owners": summary["reported_owners"],
                "seed": seed, "shot": shot, "unit": "e/3", "record_bytes": WIDTH,
                "missing_i8": ABSENT, "charge_thirds": list(CHARGE_THIRDS), "counts": counts,
                "fields": ["primary_slot_0", "primary_slot_1", "primary_slot_2", "booked_idle_outward",
                           "booked_idle_returned", "initial_charge", "settled_charge", "booked_slot"],
                "reference": "change from the prepared seam value; no absolute balanced initialization",
                "stock_read": "sharp charge on matched maximally entangled singles; both strict endpoints share one joint outcome",
                "booking_read": "same admitted sibling reservations on a fresh idle full-exchange and inverse cohort",
                "key_encoding": "u64 native offset relative to geometry address_base for a slice, native index on a sphere",
                "producer_sha256": source_hash, "input_sha256": inputs, "electric_sha256": digest(raw),
            }
            (work / receipt.name).write_text(json.dumps(report, indent=2) + "\n")
            raw.replace(out)
            (work / receipt.name).replace(receipt)
        return report
    finally:
        os.close(fd)


def decode(record, cut=2):
    if len(record) != WIDTH or cut not in (0, 1, 2, 3):
        raise ValueError("Expected one eight-byte electric observation and a valid cut")
    vals = [int(x) - 256 if x > 127 else int(x) for x in record]
    result = {"unit": "e/3", "initial_charge": vals[5]}
    if cut >= 1:
        result.update(settled_charge=vals[6], primary_outward_flux_change=[
            None if v == ABSENT else int(v) for v in vals[:3]])
    if cut >= 2:
        result["booked_idle_comparison"] = None if vals[7] == ABSENT else {
            "slot": vals[7], "outward_after_exchange": vals[3], "outward_after_inverse": vals[4]}
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--seed", type=int, required=True)
    parser.add_argument("--shot", type=int, default=0)
    args = parser.parse_args()
    print(json.dumps(acquire(args.directory, args.seed, args.shot), indent=2))
