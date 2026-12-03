"""Read a deposited versioned single-observer journal by local version or native origin."""
import argparse
from contextlib import ExitStack
from hashlib import file_digest
import json
from pathlib import Path
from zipfile import ZipFile

import numpy as np


def packed_blocks(path, size):
    """Yield cumulative native offsets, arrival versions and sharp readings using bounded memory."""
    layout = (("offset_delta", "<u8"), ("version_delta", "<i4"), ("port_and_load", "u1"))
    with ZipFile(path) as archive, ExitStack() as stack:
        streams = []
        for name, dtype in layout:
            handle = stack.enter_context(archive.open(name + ".npy"))
            version = np.lib.format.read_magic(handle)
            if version == (1, 0):
                shape, order, actual = np.lib.format.read_array_header_1_0(handle)
            elif version == (2, 0):
                shape, order, actual = np.lib.format.read_array_header_2_0(handle)
            else:
                raise ValueError("Unsupported native NPY header")
            if shape != (size,) or order or actual != np.dtype(dtype):
                raise ValueError("Journal column layout differs for " + name)
            streams.append((handle, actual))
        previous_key = previous_version = 0
        for start in range(0, size, 262144):
            count = min(size-start, 262144)
            cols = [np.frombuffer(fp.read(count*t.itemsize), dtype=t) for fp,t in streams]
            if any(len(c) != count for c in cols):
                raise ValueError("Truncated journal column")
            offsets, steps, kinds = cols
            keys = np.cumsum(offsets, dtype="<u8") + np.uint64(previous_key)
            versions = np.cumsum(steps, dtype=np.int64) + previous_version
            if np.any(keys[1:] <= keys[:-1]) or (start and keys[0] <= previous_key):
                raise ValueError("Native origin offsets repeat or wrap")
            previous_key, previous_version = int(keys[-1]), int(versions[-1])
            yield keys, versions, kinds
        if any(fp.read(1) for fp,_ in streams):
            raise ValueError("Trailing journal data")


def lookup(receipt, version=None, origin=None, limit=20, journal=None):
    report = json.loads(receipt.read_text())
    path = journal if journal is not None else receipt.parent / report["journal"]
    with path.open("rb") as archive:
        if file_digest(archive, "sha256").hexdigest() != report["journal_file_sha256"]:
            raise ValueError("Journal archive failed its published digest")
    base = int(report["key_offset_base"])
    last = report["last_exact_version"]
    seal = last+1 if report["closure_certified"] else None
    if version is not None and (version < 0 or (version > last and version != seal)):
        raise ValueError(f"Version outside certified journal range 0..{last}, seal {seal}")
    offset = origin-base if version is None else None
    entries = []
    matched = 0
    if version != seal or version is None:
        for keys, versions, kinds in packed_blocks(path, report["origin_count"]):
            if version is not None:
                which = np.flatnonzero(versions == version)
            elif offset < int(keys[0]):
                break
            elif offset > int(keys[-1]):
                continue
            else:
                i = int(np.searchsorted(keys, np.uint64(offset)))
                which = [i] if int(keys[i]) == offset else []
            matched += len(which)
            for i in which[:max(0,limit-len(entries))]:
                r = int(versions[i])
                slot, load = divmod(int(kinds[i]), 4)
                supplier = report["supplier_offsets_by_native_slot"][slot] if r else None
                entries.append({"origin": str(base+int(keys[i])), "version": r, "observed_sharp_load": load,
                                "native_slot": slot if r else None, "supplier_version": r-1 if r else None,
                                "supplier_owner": str(base+int(supplier)) if supplier is not None else None})
            if version is None:
                break
    return {"observer": str(report["observer_native_address"]), "last_exact_version": last,
            "seal_version": seal, "matched_readings": matched, "returned_readings": len(entries),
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
