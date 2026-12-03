"""Build lossless range indexes from each authenticated native electric-release journal."""
import hashlib
import json

import numpy as np


FIELDS = np.dtype([("key", "<u8"), ("port_and_load", "u1")])
PAGE = 4096


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def write_json(path, value):
    path.write_text(json.dumps(value, separators=(",", ":"))+"\n")



def selected(out, key, source, report, journal_hash, observer, base=0):
    dest = out/key
    dest.mkdir(parents=True, exist_ok=True)
    if sha(source) != journal_hash:
        raise ValueError(f"Original journal digest differs for {key}")
    with np.load(source) as packed:
        ids = np.cumsum(packed["offset_delta"], dtype="<u8")
        versions = np.cumsum(packed["version_delta"], dtype="<i4")
        kinds = packed["port_and_load"]
    depth = report["last_exact_version"]
    if (len(ids) != report["origin_count"] or versions.min() != 0 or versions.max() != depth
            or np.any(ids[:-1] >= ids[1:]) or len(np.flatnonzero(versions == 0)) != 1
            or int(ids[versions == 0].item()) + base != observer
            or not np.all((kinds // 4 <= 3) & (kinds % 4 <= 2))):
        raise ValueError(f"Invalid origin/arrival columns for {key}")
    order = np.argsort(versions, kind="stable")
    records = np.empty(len(ids), FIELDS)
    records["key"], records["port_and_load"] = ids[order], kinds[order]
    records.tofile(dest/"version-entries.bin")
    counts = np.bincount(versions, minlength=depth+1)
    offsets = np.r_[0, counts.cumsum()].tolist()
    assert len(counts) == depth+1 and all(counts > 0)
    # Independently verify that ordered groups recover every native source and slot.
    decoded = np.memmap(dest/"version-entries.bin", dtype=FIELDS, mode="r")
    assert np.array_equal(decoded["key"], ids[order]) and np.array_equal(decoded["port_and_load"], kinds[order])
    assert np.array_equal(np.repeat(np.arange(depth+1), counts), versions[order])
    write_json(dest/"versions.json", {
        "observer":str(observer), "key_offset_base":str(base), "offsets":offsets,
        "supplier_offsets_by_native_slot":report["supplier_offsets_by_native_slot"],
        "first_halo_version":report.get("first_halo_version"),
        "seal_version":depth+1 if report.get("closure_certified") else None,
        "origin_count":len(ids), "last_exact_version":depth, "original_archive_sha256":journal_hash,
        "entry_bytes":FIELDS.itemsize, "entries_sha256":sha(dest/"version-entries.bin")})


def material_map(out, key, ids, mask, base):
    reporting = np.flatnonzero(mask).astype("<u4")
    reporting.tofile(out/key/"reporting-indices.u32")
    if np.any(ids[:-1] >= ids[1:]):
        raise ValueError("Native addresses must increase")
    write_json(out/key/"material-index.json", {
        "owners":len(ids), "reporting":len(reporting), "key_offset_base":str(base),
        "first_keys_by_page":ids[::PAGE].tolist(), "owners_per_page":PAGE,
        "reporting_before_page":np.searchsorted(reporting, np.arange(0,len(ids),PAGE)).tolist()})
