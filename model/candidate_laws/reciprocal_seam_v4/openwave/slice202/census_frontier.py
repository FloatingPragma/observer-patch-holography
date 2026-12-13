"""Predict new arrivals using old radius-7904 local receipts, then verify the new journal."""

import argparse
from contextlib import ExitStack
from hashlib import sha256
import json
from pathlib import Path
from zipfile import ZipFile

import numpy as np

HERE = Path(__file__).resolve().parent
REF = json.loads((HERE / "census_7904.json").read_bytes())
DEPTH = 7904
EXPECTED = 981
EXPECTED_PARTNERS = {"charged": 496, "neutral": 485}


def require(ok, msg):
    if not np.all(ok):
        raise ValueError(msg)


def digest(path):
    with path.open("rb") as f:
        h = sha256()
        while part := f.read(8 << 20):
            h.update(part)
        return h.hexdigest()


def blocks(path, n):
    with ExitStack() as stack:
        z = stack.enter_context(ZipFile(path))
        cols = []
        for key, dt in (
            ("offset_delta", "<u8"),
            ("version_delta", "<i4"),
            ("port_and_load", "u1"),
        ):
            f = stack.enter_context(z.open(key + ".npy"))
            fmt = np.lib.format.read_magic(f)
            require(fmt in ((1, 0), (2, 0)), "unsupported NPY")
            read = (
                np.lib.format.read_array_header_1_0
                if fmt == (1, 0)
                else np.lib.format.read_array_header_2_0
            )
            shape, col, dtype = read(f)
            require(shape == (n,) and not col and dtype == np.dtype(dt), "column")
            cols.append((f, dtype))
        step = 1 << 20
        last = -1
        version = 0
        for start in range(0, n, step):
            size = min(step, n - start)
            a, b, c = (
                np.frombuffer(f.read(size * dt.itemsize), dt, count=size)
                for f, dt in cols
            )
            k = np.cumsum(a, dtype=np.uint64) + np.uint64(max(last, 0))
            v = np.cumsum(b, dtype=np.int64) + version
            require(int(k[0]) > last and np.all(k[1:] > k[:-1]), "keys out of order")
            last, version = int(k[-1]), int(v[-1])
            yield k, v, c
        require(not any(f.read(1) for f, _ in cols), "trailing data")


def receipt(root, old):
    path = root / "level202-central.json"
    record = json.loads(path.read_text())
    archive = root / "level202-central-journal.npz"
    h = digest(archive)
    require(h == record["journal_file_sha256"], "journal hash")
    if old:
        require(
            digest(path) == REF["inputs_sha256"][path.name]
            and h == REF["inputs_sha256"][archive.name],
            "old acquisition",
        )
    require(
        record["key_offset_base"] == REF["key_offset_base"]
        and record["observer_native_address"] == REF["central_observer"]
        and record["base_seed"] == REF["seed"],
        "different preparation",
    )
    return record, archive


def sample(root, n, name, dt, w, ids):
    """Read large material tables sequentially and retain only requested rows."""
    h = sha256()
    path = root / "material" / name
    dt = np.dtype(dt)
    print("Checking", name, flush=True)
    picked = np.empty((n if ids is None else len(ids), w), dtype=dt)
    with path.open("rb") as f:
        step = (1 << 24) // (w * dt.itemsize)
        for i in range(0, n, step):
            end = min(i + step, n)
            part = f.read((end - i) * w * dt.itemsize)
            h.update(part)
            values = np.frombuffer(part, dtype=dt).reshape(end - i, w)
            if ids is None:
                picked[i:end] = values
            else:
                lo, hi = ids.searchsorted([i, end])
                picked[lo:hi] = values[ids[lo:hi] - i]
        require(not f.read(1), "material size")
    require(
        h.hexdigest() == REF["inputs_sha256"]["material/" + name],
        "material hash " + name,
    )
    return picked


def extract(root):
    r, archive = receipt(root, True)
    n = r["buffered_owners"]
    last = []
    for k, v, c in blocks(archive, r["origin_count"]):
        sel = v == DEPTH
        last.append(np.column_stack([k[sel], c[sel].astype(np.uint64)]))
    outer = np.vstack(last)
    keys = sample(root, n, "keys.u64", "<u8", 1, None).ravel()
    ids = keys.searchsorted(outer[:, 0])
    require(keys[ids] == outer[:, 0], "unknown frontier")
    graph = sample(root, n, "neighbors.u32", "<u4", 3, ids)
    rev = sample(root, n, "reverse.u8", "u1", 3, ids)
    require(graph < n, "frontier outside old buffer")
    local = np.unique(np.r_[ids, graph.ravel()])
    core = sample(root, n, "core-mask.u8", "u1", 1, local).ravel()
    e = sample(root, n, "electric.i8", "i1", 8, local)
    rows = sample(root, n, "rows.u8", "u1", 48, local)
    at = local.searchsorted(ids)
    require(
        (core[at] == 1) & (rows[at, 0] == outer[:, 1] % 4), "frontier home mismatch"
    )
    formed = np.flatnonzero(rows[at, 2] == 2)
    s = rows[at[formed], 3]
    require(s < 3, "birth slot")
    peer = graph[formed, s]
    t = rev[formed, s]
    require(t < 3, "partner slot")
    a, b = at[formed], local.searchsorted(peer)
    require(
        (rows[b, 2] == 2)
        & (rows[b, 3] == t)
        & (rows[a, 0] + rows[b, 0] == 2)
        & (rows[a, 1] == 1)
        & (rows[b, 1] == 1)
        & (rows[a, 4 + s] >> 4 == 1)
        & (rows[b, 4 + t] >> 4 == 1)
        & (e[a, 6] + e[b, 6] == -3)
        & (e[a, s] == -e[b, t])
        & (e[a, 6] - e[a, 5] == e[a, s])
        & (e[b, 6] - e[b, 5] == e[b, t]),
        "birth mismatch",
    )
    # Find every partner that already occurs, at any old arrival version.
    prior = locate(archive, r["origin_count"], keys[peer])
    require((prior[:, 0] < 0) | (prior[:, 0] >= DEPTH - 1), "enrolled distance")
    missing = np.flatnonzero(prior[:, 0] < 0)
    out = []
    for i in missing:
        j = formed[i]
        out.append(
            [
                int(z)
                for z in (
                    keys[ids[j]],
                    outer[j, 1],
                    s[i],
                    e[a[i], 6],
                    keys[peer[i]],
                    rows[b[i], 0],
                    t[i],
                    e[b[i], 6],
                    core[b[i]],
                )
            ]
        )
    require(
        len(out) == EXPECTED and len({x[4] for x in out}) == EXPECTED,
        "unexpected missing partners",
    )
    split = {
        "charged": sum(x[7] == -3 for x in out),
        "neutral": sum(x[7] == 0 for x in out),
    }
    require(split == EXPECTED_PARTNERS, "unexpected charge split")
    return dict(
        schema="oph.frontier.targets.v1",
        manifest_sha256=REF["manifest_sha256"],
        prior_sha256=REF["inputs_sha256"][archive.name],
        old_version=DEPTH,
        old_origins_at_last=len(outer),
        old_strict_at_last=len(formed),
        old_partner_versions={
            str(d): int((prior[:, 0] == d).sum()) for d in (DEPTH - 1, DEPTH)
        },
        expected_version=DEPTH + 1,
        expected_count=EXPECTED,
        matched_shot_partners=split,
        outside_old_core=sum(x[-1] == 0 for x in out),
        columns=[
            "origin_offset",
            "origin_slot_times_4_plus_home_load",
            "origin_bond_slot",
            "origin_charge_thirds",
            "target_offset",
            "target_home_load",
            "target_bond_slot",
            "target_charge_thirds",
            "target_in_old_core",
        ],
        targets=out,
    )


def locate(path, n, targets):
    out = np.full((len(targets), 2), -1, dtype=np.int64)
    for keys, v, c in blocks(path, n):
        want = np.flatnonzero((targets >= keys[0]) & (targets <= keys[-1]))
        j = keys.searchsorted(targets[want])
        i = keys[j] == targets[want]
        out[want[i], 0] = v[j[i]]
        out[want[i], 1] = c[j[i]]
    return out


def assess(rows, found, depth):
    half = len(rows)
    old, new = found[:half], found[half:]
    require(len(new) == half and len(np.unique(rows[:, 4])) == half, "target count")
    require((old[:, 0] == depth) & (old[:, 1] == rows[:, 1]), "old arrival changed")
    require(new[:, 0] == depth + 1, "wrong partner arrival")
    require(
        ((new[:, 1] & 3) == rows[:, 5]) & (new[:, 1] >= 0) & (new[:, 1] < 12),
        "partner home mismatch",
    )
    return dict(
        verified=half,
        target_version=depth + 1,
        target_loads=np.bincount(new[:, 1] % 4, minlength=3).tolist(),
        ingress_slots=np.bincount(new[:, 1] // 4, minlength=3).tolist(),
        ingress_same=int(np.sum(old[:, 1] // 4 == new[:, 1] // 4)),
        examples=[
            dict(
                source_offset=int(rows[i, 0]),
                target_offset=int(rows[i, 4]),
                old_arrival=old[i].tolist(),
                new_arrival=new[i].tolist(),
            )
            for i in sorted({0, half // 2, half - 1})
        ],
    )


def verify(root, targets):
    target = json.loads(targets.read_bytes())
    r, archive = receipt(root, False)
    require(
        target["manifest_sha256"] == REF["manifest_sha256"]
        and target["prior_sha256"] == REF["inputs_sha256"][archive.name],
        "old target manifest",
    )
    nested = r["nested_control"]
    require(
        r["last_exact_version"] >= DEPTH + 1
        and nested["previous_prefix_sha256"] == target["prior_sha256"]
        and nested["unchanged_through_version"] == DEPTH
        and nested["matched_origin_value_version_and_slot"] == REF["journal_origins"],
        "missing nested journal comparison",
    )
    rows = np.asarray(target["targets"], dtype=np.int64)
    require(
        rows.shape == (EXPECTED, 9) and target["expected_version"] == DEPTH + 1,
        "target format",
    )
    found = locate(
        archive, r["origin_count"], np.r_[rows[:, 0], rows[:, 4]].astype(np.uint64)
    )
    checked = assess(rows, found, DEPTH)
    return dict(
        schema="oph.frontier.verify.v1",
        target_file_sha256=digest(targets),
        central_receipt_sha256=digest(root / "level202-central.json"),
        journal_sha256=r["journal_file_sha256"],
        prior_sha256=target["prior_sha256"],
        seed=r["base_seed"],
        central_observer=r["observer_native_address"],
        supplier_offsets_by_native_slot=r["supplier_offsets_by_native_slot"],
        last_exact_version=r["last_exact_version"],
        arrival_fields=["version", "ingress_slot_times_4_plus_home_load"],
        **checked,
        scope="Journal verifies arrival and initial load. Charges belong only to the old local electric copy.",
    )


def save(path, record):
    path.write_text(json.dumps(record, separators=(",", ":")) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("command", choices=("prepare", "verify"))
    parser.add_argument("run", type=Path)
    parser.add_argument("--targets", type=Path, default=HERE / "census_targets.json")
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    if args.command == "prepare":
        data = extract(args.run)
        if args.output:
            save(args.output, data)
        else:
            require(
                data == json.loads(args.targets.read_bytes()), "predictions changed"
            )
    else:
        data = verify(args.run, args.targets)
        if args.output:
            args.output.write_text(json.dumps(data, indent=2) + "\n")
    print(json.dumps({k: v for k, v in data.items() if k != "targets"}, indent=2))
