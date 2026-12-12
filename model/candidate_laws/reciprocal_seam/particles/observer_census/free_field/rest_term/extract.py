"""Extract authenticated two-ring charts and outward readings for the independent field experiment."""

import argparse
import gzip
import json
from pathlib import Path
import subprocess
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
PARENT = HERE.parent
sys.path.insert(0, str(PARENT.parent))
from replay import PIN, RUN, check, inputs, digest, require  # noqa: E402


def gather(path, kind, width, indices, n):
    # Keep external archive access sequential.
    print("Reading", path.name, flush=True)
    out = np.empty((len(indices), width), dtype=kind)
    step = 1 << 19
    with path.open("rb") as source:
        for lo in range(0, n, step):
            hi = min(lo + step, n)
            data = np.fromfile(source, dtype=kind, count=(hi - lo) * width).reshape(
                -1, width
            )
            a, b = indices.searchsorted([lo, hi])
            out[a:b] = data[indices[a:b] - lo]
        require(not source.read(1), "Extra data")
    return out


def collect(folder, cache, meta, mesh, verify):
    ref = json.loads((PARENT / "spectrum.json").read_bytes())
    require(ref["manifest_sha256"] == PIN and ref["mesh"] == mesh, "Wrong mesh")
    pairs = PARENT / "pairs.json"
    require(digest(pairs) == ref["pairs_sha256"], "Different catalogue")
    rows = json.loads(pairs.read_bytes())

    def read(name):
        return np.memmap(cache / name, mode="r", dtype="<u4")

    K, start, arcs = read("corners"), read("start"), read("arcs").reshape(-1, 2)

    def edges(f):
        return arcs[start[f] : start[f + 1]].tolist()

    patches = []
    for a, b, lam, *rest in rows:
        ids = [a, b]
        reached = {a, b}
        complete = True
        for radius in (1, 2):
            more = {v for f in ids for v, d in edges(f)} - reached
            if 0 in more:
                require(radius == 2, "Missing first ring")
                more.remove(0)
                complete = False
            ids += sorted(more)
            reached.update(more)
        index = {v: i for i, v in enumerate(ids)}
        left, right, darts = [], [], []
        for i, f in enumerate(ids):
            for v, d in edges(f):
                j = index.get(v, -1)
                if j < 0 or i < j:
                    left.append(i)
                    right.append(j)
                    darts.append(d)
        patches.append(
            dict(
                ids=ids,
                left=left,
                right=right,
                dart=darts,
                corners=K[ids].tolist(),
                complete=complete,
            )
        )
    unique = np.unique(
        np.array([d for p in patches for d in p["dart"]], dtype=np.int64)
    )
    print(
        len(unique),
        "directed inputs",
        sum(p["complete"] for p in patches),
        "full patches",
        flush=True,
    )
    n = meta["owners"]
    ix, slot = divmod(unique, 3)
    origins, j = np.unique(ix, return_inverse=True)
    peer = gather(folder / "neighbors.u32", "<u4", 3, origins, n)[j, slot]
    back = gather(folder / "reverse.u8", "u1", 3, origins, n)[j, slot]
    owners = np.union1d(origins, peer)
    x, y = owners.searchsorted(ix), owners.searchsorted(peer)
    keys = gather(folder / "keys.u64", "<u8", 1, owners, n).ravel()
    port = gather(folder / "ports.u8", "u1", 3, owners, n)
    flux = gather(folder / "electric.i8", "i1", 8, owners, n)
    records = gather(folder / "rows.u8", "u1", 48, owners, n)
    guards = records[:, 4:7] >> 4
    formed = records[:, 2] == 2
    require(
        np.all(formed == (guards == 1).any(axis=1)) and np.all(records[:, 47] == 1),
        "Repair roles",
    )
    e = flux[x, slot]
    require(
        np.all(np.isin(e, [0, 3, -3])) and np.array_equal(e, -flux[y, back]),
        "Nonreciprocal",
    )
    strict = guards[x, slot]
    require(
        np.array_equal(strict, guards[y, back])
        and strict.max() <= 1
        and not e[strict == 0].any(),
        "Sign or enrollment",
    )
    names = np.column_stack(
        [
            keys[x],
            slot,
            port[x, slot],
            keys[y],
            back,
            port[y, back],
            formed[x],
            formed[y],
            strict,
        ]
    ).astype(np.int64)
    for row, p in zip(rows, patches, strict=True):
        idx = unique.searchsorted(p.pop("dart"))
        p["e"] = e[idx].tolist()
        p["taps"] = names[idx].tolist()
        p["before"] = flux[x[idx], 5].tolist()
        for k, edge in enumerate(row[-1]):
            require(
                p["taps"][k][:6] == edge[:6]
                and p["taps"][k][8] == edge[8]
                and p["e"][k] == edge[6],
                "Opening",
            )
    raw = json.dumps(patches, separators=(",", ":")).encode()
    path = HERE / "patches.json.gz"
    if verify:
        require(gzip.decompress(path.read_bytes()) == raw, "Different patches")
    else:
        path.write_bytes(gzip.compress(raw, mtime=0))
    print("Verified", len(patches), "two-ring patches")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    inputs(parser)
    args = parser.parse_args()
    folder = args.material or args.archive / RUN / "material"
    meta = check(args.archive, folder)
    geo = json.loads((folder / "geometry.json").read_text())
    require(
        sys.byteorder == "little"
        and geo["level"] == 202
        and int(geo["center"]) - int(geo["address_base"]) == 1597151118,
        "Observer",
    )
    cache = args.scratch.resolve()
    cache.mkdir(parents=True, exist_ok=True)
    exe = cache / "mesh.bin"
    subprocess.run(
        ["c++", "-std=c++17", "-O3", PARENT / "mesh.cpp", "-o", exe], check=True
    )
    mesh = json.loads(
        subprocess.check_output(
            [exe, folder, cache, str(meta["owners"]), str(geo["center_index"])]
        )
    )
    collect(folder, cache, meta, mesh, args.verify)


if __name__ == "__main__":
    main()
