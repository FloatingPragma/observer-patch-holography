"""Compare a Level 202 home journal with local strict, quiet and booked receipts.

python3 census.py RUN_DIRECTORY OUTPUT_DIRECTORY
The run directory contains level202-central.json, the NPZ it names and material/.
Only NumPy and Python 3.10+ are required. The summary contains no bulk rows.
"""

import argparse
from collections import Counter
from contextlib import ExitStack
import hashlib
import json
from pathlib import Path
from zipfile import ZipFile

import numpy as np

BLOCK = 1 << 19
LAYOUT = {
    "keys.u64": ("<u8", 1),
    "core-mask.u8": ("u1", 1),
    "rows.u8": ("u1", 48),
    "neighbors.u32": ("<u4", 3),
    "reverse.u8": ("u1", 3),
    "ports.u8": ("u1", 3),
    "electric.i8": ("i1", 8),
}


def require(ok, msg):
    if not np.all(ok):
        raise ValueError(msg)


def digest(path):
    h = hashlib.sha256()
    with path.open("rb") as f:
        while data := f.read(8 << 20):
            h.update(data)
    return h.hexdigest()


def journal(path, r, keys, core, rows):
    # Each row holds 16 * arrival version + 4 * slot + initial load.
    out = np.full(len(keys), -1, dtype=np.int32)
    n = r["origin_count"]
    depth = r["last_exact_version"]
    require(0 <= depth < 2**27, "version range")
    load = np.zeros(3, dtype=np.int64)
    slot = np.zeros(4, dtype=np.int64)
    horizon = 0
    center = int(r["observer_native_address"]) - int(r["key_offset_base"])
    last = version = 0
    with ZipFile(path) as z, ExitStack() as stack:
        cols = []
        for name, dt in (
            ("offset_delta", "<u8"),
            ("version_delta", "<i4"),
            ("port_and_load", "u1"),
        ):
            f = stack.enter_context(z.open(name + ".npy"))
            fmt = np.lib.format.read_magic(f)
            require(fmt in ((1, 0), (2, 0)), "journal NPY version")
            reader = (
                np.lib.format.read_array_header_1_0
                if fmt == (1, 0)
                else np.lib.format.read_array_header_2_0
            )
            shape, order, dtype = reader(f)
            require(
                shape == (n,) and not order and dtype == np.dtype(dt), "journal column"
            )
            cols.append((f, dtype))
        for start in range(0, n, BLOCK):
            size = min(BLOCK, n - start)
            a, b, c = (
                np.frombuffer(f.read(size * dt.itemsize), dt, count=size)
                for f, dt in cols
            )
            k = np.cumsum(a, dtype=np.uint64) + np.uint64(last)
            v = np.cumsum(b, dtype=np.int64) + version
            require(
                (not start or int(k[0]) > last) and np.all(k[1:] > k[:-1]),
                "journal ordering",
            )
            last, version = int(k[-1]), int(v[-1])
            left, right = keys.searchsorted([k[0], k[-1]])
            ids = left + keys[left : right + 1].searchsorted(k)
            require(
                ids[-1] < len(keys) and np.all(keys[ids] == k), "unknown journal origin"
            )
            require(
                (v >= 0)
                & (v <= depth)
                & ((v == 0) == (k == center))
                & ((c // 4 == 3) == (v == 0))
                & (c < 16),
                "journal slot or version",
            )
            require(
                (core[ids] == 1) & (rows[ids, 0] == (c % 4)) & (c % 4 < 3),
                "initial home load",
            )
            out[ids] = 16 * v + c
            load += np.bincount(c % 4, minlength=3)
            slot += np.bincount(c // 4, minlength=4)
            horizon = max(horizon, int(v.max()))
        require(not any(f.read(1) for f, _ in cols), "trailing journal data")
    require(
        horizon == depth
        and slot[3] == 1
        and load.tolist() == r["load_counts"]
        and slot.tolist() == r["ingress_counts_slots_0_1_2_self"],
        "journal totals",
    )
    return out


def compare(data, arrival):
    keys, core, r, graph, rev, ports, e = (data[k] for k in LAYOUT)
    n = len(keys)
    c = Counter()
    samples = {}
    rank = r[:, 8:14].view("<u2")

    def origin(i):
        v = int(arrival[i])
        return dict(
            offset=int(keys[i]),
            row=int(i),
            home_load=int(r[i, 0]),
            arrival_version=v // 16 if v >= 0 else None,
            ingress_slot=(v // 4) % 4 if v >= 16 else None,
        )

    def sample(name, i, j, s, t):
        if name in samples:
            return
        i, j, s, t = map(int, (i, j, s, t))
        samples[name] = dict(
            double=origin(i),
            vacancy=origin(j),
            slots=[s, t],
            ports=[int(ports[i, s]), int(ports[j, t])],
            rank=int(rank[i, s]),
            primary_bytes=[int(r[i, 4 + s]), int(r[j, 4 + t])],
            outward_thirds=[int(e[i, s]), int(e[j, t])],
            settled_thirds=[int(e[i, 6]), int(e[j, 6])],
        )

    for start in range(0, n, BLOCK):
        b = slice(start, min(n, start + BLOCK))
        loc = r[b]
        m = core[b] == 1
        require(
            (core[b] <= 1) & (~m | ((loc[:, 47] == 1) & (loc[:, 0] <= 2))),
            "uncertified core",
        )
        k = keys[max(0, start - 1) : b.stop]
        require(k[1:] > k[:-1], "material ordering")
        c["core_owners"] += int(m.sum())
        c["core_strict_halves"] += int((m & (loc[:, 2] == 2)).sum())
        double = np.flatnonzero(m & (loc[:, 0] == 2)) + start
        for s in range(3):
            x = double[rank[double, s] > 0]
            y = graph[x, s]
            require(y < n, "missing enrolled opposite end")
            ix = (core[y] == 1) & (r[y, 0] == 0)
            x, y = x[ix], y[ix]
            if not len(x):
                continue
            t = rev[x, s].astype(np.intp)
            require(t < 3, "reverse slot")
            d = rank[x, s]
            require(
                (graph[y, t] == x)
                & (rev[y, t] == s)
                & (rank[y, t] == d)
                & (d < 65535)
                & ((r[x, 7] >> s) & 1 == 1)
                & ((r[y, 7] >> t) & 1 == 1),
                "nonreciprocal enrollment",
            )
            u, w = r[x, 4 + s], r[y, 4 + t]
            require(
                ((u >> 4) == (w >> 4))
                & ((u >> 4) <= 1)
                & ((u & 3) == ((w >> 2) & 3))
                & ((w & 3) == ((u >> 2) & 3)),
                "opposite readings",
            )
            strict = (u >> 4) == 1
            both = (arrival[x] >= 0) & (arrival[y] >= 0)
            # A home double/vacancy can have become a single at a prior service.
            first = np.ones(len(x), bool)
            for z in (x, y):
                for j in range(3):
                    a = rank[z, j]
                    first &= (a == 0) | (a >= d)
            require(~first | strict, "first service failed")
            require(
                (e[x, s] == -e[y, t]) & np.isin(e[x, s], [0, 3]),
                "opposite electric shifts",
            )
            require(
                strict | ((e[x, s] == 0) & (((u & 3) == 1) | ((w & 3) == 1))),
                "quiet control",
            )
            for label, mask in (
                ("opposite_homes", True),
                ("strict", strict),
                ("quiet", ~strict),
                ("first_both", first),
                ("nonzero_strict", strict & (e[x, s] == 3)),
            ):
                c[label] += (
                    int(np.count_nonzero(mask)) if label != "opposite_homes" else len(x)
                )
                c["journal_" + label] += int(np.count_nonzero(both & mask))
            for key, choose in (
                ("quiet", ~strict),
                ("zero", strict & (e[x, s] == 0)),
                ("transfer", strict & (e[x, s] == 3)),
            ):
                if key not in samples and np.any(both & choose):
                    z = (both & choose).argmax()
                    sample(key, x[z], y[z], s, t[z])
            a, b, bt = x[strict], y[strict], t[strict]
            require(
                (u[strict] == 18)
                & (w[strict] == 24)
                & (r[a, 3] == s)
                & (r[b, 3] == bt)
                & (r[a, 1] == 1)
                & (r[b, 1] == 1)
                & (r[a, 2] == 2)
                & (r[b, 2] == 2)
                & (e[a, 5] == -3)
                & (e[b, 5] == 0)
                & (e[a, 6] == e[a, s] - 3)
                & (e[b, 6] == e[b, bt]),
                "strict endpoints",
            )
            # The observer comparison counts terminal receipts from either half.
            for src, partner in ((a, b), (b, a)):
                ix = r[src, 22] == 1
                p, q = src[ix], partner[ix]
                route = r[p, 23].astype(np.intp)
                require(route < 3, "booked slot")
                dest = graph[p, route]
                on = rev[p, route].astype(np.intp)
                require((dest < n) & (on < 3), "terminal address")
                take = (dest != q) & (core[dest] == 1)
                p, q, dest, route, on = (v[take] for v in (p, q, dest, route, on))
                raw, correct = r[p, 35], r[p, 36]
                inc = 16 + 2 * (raw & 1) + (correct & 1)
                require(
                    (graph[dest, on] == p)
                    & (rev[dest, on] == route)
                    & (r[dest, 37 + on] == inc)
                    & (raw < 4)
                    & (correct < 4)
                    & (r[q, 45] == r[p, 34] >> 2)
                    & (r[q, 46] == (raw >> 1) + 2 * (correct >> 1)),
                    "terminal copies",
                )
                require(
                    (e[p, 7] == route)
                    & (e[dest, 7] == on)
                    & (e[p, 3] == -e[dest, 3])
                    & (e[p, 4] == -e[dest, 4])
                    & (e[p, 4] == e[p, route]),
                    "terminal electric copies",
                )
                c["third_receipts"] += len(p)
                c["third_receipts_all_homes_in_journal"] += int(
                    ((arrival[p] >= 0) & (arrival[q] >= 0) & (arrival[dest] >= 0)).sum()
                )
                for flag, name in ((0, "lower"), (1, "upper")):
                    choose = ((r[p, 34] & 3) == 2) & ((correct & 1) == flag)
                    c["third_z_" + name] += int(choose.sum())
                    if name not in samples and choose.any():
                        j = choose.argmax()
                        samples[name] = dict(
                            source=origin(p[j]),
                            partner=origin(q[j]),
                            receiver=origin(dest[j]),
                            route_slots=[int(route[j]), int(on[j])],
                            incoming=int(inc[j]),
                            source_raw=int(raw[j]),
                            source_corrected=int(correct[j]),
                            axes=int(r[p[j], 34]),
                            partner_copy=int(r[q[j], 46]),
                        )
    c["core_halves_with_partner_outside"] = c["core_strict_halves"] - 2 * c["strict"]
    require(c["core_halves_with_partner_outside"] >= 0, "strict coverage")
    return dict(counts=dict(c), examples=samples)


def read(root):
    base = root / "material"
    central = root / "level202-central.json"
    r = json.loads(central.read_bytes())
    el = json.loads((base / "electric-summary.json").read_bytes())
    require(
        r["level"] == 202
        and r["base_seed"] == el["seed"] == 2026120202
        and el["shot"] == 0,
        "source preparation",
    )
    n = r["buffered_owners"]
    require(
        n == el["owners"] and r["reporting_owners"] == el["reported_owners"],
        "owner counts",
    )
    manifest = root / "manifest.json"
    files = json.loads(manifest.read_bytes())["files"] if manifest.exists() else {}
    known = {**r["inputs_sha256"], "electric.i8": el["electric_sha256"]}
    data = {}
    hashes = {}
    path = root / "level202-central-journal.npz"
    for f in [
        central,
        path,
        base / "electric-summary.json",
        *(base / k for k in LAYOUT),
    ]:
        key = f.relative_to(root).as_posix()
        h = hashes[key] = digest(f)
        if f.name in known:
            require(h == known[f.name], "primary digest " + key)
        if files:
            entry = files[root.name + "/" + key]
            require(
                entry["sha256"] == h and entry["bytes"] == f.stat().st_size,
                "manifest digest " + key,
            )
    require(hashes[path.name] == r["journal_file_sha256"], "journal digest")
    for k, (dt, w) in LAYOUT.items():
        x = np.memmap(base / k, dtype=dt, mode="r")
        require(len(x) == n * w, "owner table " + k)
        data[k] = x if w == 1 else x.reshape(n, w)
    seen = journal(path, r, data["keys.u64"], data["core-mask.u8"], data["rows.u8"])
    report = compare(data, seen)
    require(report["counts"]["core_owners"] == r["reporting_owners"], "reporting core")
    return dict(
        schema="oph.primary-census.v1",
        release=r["release"],
        seed=r["base_seed"],
        run=root.name,
        manifest_sha256=digest(manifest) if files else None,
        inputs_sha256=hashes,
        key_offset_base=r["key_offset_base"],
        central_observer=r["observer_native_address"],
        journal_origins=r["origin_count"],
        last_exact_version=r["last_exact_version"],
        supplier_offsets_by_native_slot=r["supplier_offsets_by_native_slot"],
        scope="Shared primary. Only initial home loads arrive in the central journal. Electric shot 0 and terminal receipts are separate local comparisons. No v4 motion or particle identity.",
        **report,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    result = read(args.run)
    args.output.mkdir(parents=True, exist_ok=True)
    (args.output / "census.json").write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps(result["counts"]))
