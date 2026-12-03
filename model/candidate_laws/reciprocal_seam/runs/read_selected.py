"""Read a deposited versioned single-observer journal by local version or native origin."""
import argparse
from hashlib import file_digest
import json
from pathlib import Path

import numpy as np


def lookup(receipt, version=None, origin=None, limit=20, journal=None):
    report = json.loads(receipt.read_text())
    path = journal if journal is not None else receipt.parent / report["journal"]
    with path.open("rb") as archive:
        if file_digest(archive, "sha256").hexdigest() != report["journal_file_sha256"]:
            raise ValueError("Journal archive failed its published digest")
    base = int(report["key_offset_base"])
    with np.load(path, allow_pickle=False) as arrays:
        keys = np.cumsum(arrays["offset_delta"], dtype="<u8")
        versions = np.cumsum(arrays["version_delta"], dtype="<i4")
        kinds = arrays["port_and_load"]
    last = report["last_exact_version"]
    seal = last+1 if report["closure_certified"] else None
    if version is not None:
        if version < 0 or (version > last and version != seal):
            raise ValueError(f"Version outside certified journal range 0..{last}, seal {seal}")
        which = np.flatnonzero(versions == version)
    else:
        offset = origin-base
        if offset<0 or offset>np.iinfo(np.uint64).max:
            which = []
        else:
            i = int(np.searchsorted(keys, np.uint64(offset)))
            which = [i] if i < len(keys) and int(keys[i]) == offset else []
    entries = []
    for i in which[:limit]:
        r = int(versions[i])
        slot, load = divmod(int(kinds[i]), 4)
        supplier = report["supplier_offsets_by_native_slot"][slot] if r else None
        entries.append({"origin": str(base+int(keys[i])), "version": r, "observed_sharp_load": load,
                        "native_slot": slot if r else None, "supplier_version": r-1 if r else None,
                        "supplier_owner": str(base+int(supplier)) if supplier is not None else None})
    return {"observer": str(report["observer_native_address"]), "last_exact_version": last,
            "seal_version": seal, "matched_readings": len(which), "returned_readings": len(entries),
            "readings": entries}


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("receipt", type=Path)
    cli.add_argument("--journal", type=Path, help="authenticated archive downloaded to another directory")
    selection = cli.add_mutually_exclusive_group(required=True)
    selection.add_argument("--version", type=int)
    selection.add_argument("--origin", type=int)
    cli.add_argument("--limit", type=int, default=20)
    args = cli.parse_args()
    if args.limit < 0:
        cli.error("--limit must be nonnegative")
    try:
        result = lookup(args.receipt, args.version, args.origin, args.limit, args.journal)
    except ValueError as error:
        cli.error(str(error))
    print(json.dumps(result, indent=2))
