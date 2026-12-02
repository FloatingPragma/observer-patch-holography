"""Build range-readable public measurement indexes from the authenticated v3 journals."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np


V3 = Path(__file__).resolve().parents[1]
RUNS = V3/"runs"
FIELDS = np.dtype([("key", "<u8"), ("port_and_load", "u1")])
PAGE = 4096


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def write_json(path, value):
    path.write_text(json.dumps(value, separators=(",", ":"))+"\n")


def receipt(path):
    return json.loads(path.read_text())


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
        "first_keys_by_page":ids[::PAGE].tolist(), "owners_per_page":PAGE})


def build(out, large_slice):
    out.mkdir(parents=True, exist_ok=True)
    for info in receipt(RUNS/"manifest.json")["runs"]:
        key = f"level{info['level']}"
        dest = out/key
        dest.mkdir(exist_ok=True)
        archive = RUNS/info["archive"]
        if sha(archive) != info["archive_sha256"]:
            raise ValueError(archive.name)
        with np.load(archive) as data:
            data["primary_rows"].tofile(dest/"rows.u8")
            data["first_receipts"].astype("<u2", copy=False).tofile(dest/"first-receipts.u16")
            data["neighbors"].astype("<u4", copy=False).tofile(dest/"neighbors.u32")
    for key, path in (("level8",RUNS/"level8-observer0.json"), ("level10",RUNS/"level10-observer0.json"),
                      ("level202-r2582",RUNS/"level202-central.json"),
                      ("level202-r3000",RUNS/"level202-r3000"/"level202-central.json")):
        info = receipt(path)
        selected(out,key,path.parent/info["journal"],info,info["journal_file_sha256"],
                 int(info["observer_native_address"]),int(info["key_offset_base"]))
    geometry = receipt(large_slice/"geometry.json")
    if sha(large_slice/"keys.u64") != info["inputs_sha256"]["keys.u64"] or sha(large_slice/"core-mask.u8") != info["inputs_sha256"]["core-mask.u8"]:
        raise ValueError("Expanded slice material address map differs")
    material_map(out,"level202-r3000",np.memmap(large_slice/"keys.u64",dtype="<u8",mode="r"),
                 np.memmap(large_slice/"core-mask.u8",dtype="u1",mode="r"),int(geometry["address_base"]))
    source = V3/"refined_patch"
    info = receipt(source/"level15.json")
    key = "level15-patch"
    selected(out,key,source/"level15-journal.npz",info["counts"][-1]["central_prefix"],
             info["archived_sha256"]["level15-journal.npz"],int(info["native_address"]))
    if sha(source/"level15-native.npz") != info["archived_sha256"]["level15-native.npz"]:
        raise ValueError("Refined material address map differs")
    with np.load(source/"level15-native.npz") as data:
        data["primary_rows"].tofile(out/key/"rows.u8")
        data["global_keys"].astype("<u8",copy=False).tofile(out/key/"keys.u64")
        data["reporting"].tofile(out/key/"core-mask.u8")
        material_map(out,key,data["global_keys"],data["reporting"],0)
    entries = {p.relative_to(out).as_posix(): {"bytes":p.stat().st_size, "sha256":sha(p)}
               for p in sorted(out.glob("*/*"))}
    write_json(out/"index.json", {"release":"20261201-versioned-v3","files":entries})


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("target",type=Path)
    p.add_argument("expanded_slice",type=Path)
    a = p.parse_args()
    build(a.target,a.expanded_slice)
