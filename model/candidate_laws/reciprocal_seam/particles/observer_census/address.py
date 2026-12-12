"""Lossless first arrivals by native row and integrity checks for bounded browser reads."""

from pathlib import Path
import argparse
import gzip
from hashlib import sha256
import json
import sys
import numpy as np

from replay import PIN, HERE, RUN, RELEASE, check, digest, inputs, record, require

sys.path.insert(0, str(HERE.parents[1] / "runs"))
from read_selected import packed_blocks

CENTER = 1597151118
BLOCK = 32768
CHUNK = 2**20
WIDTHS = {
    "keys.u64": 8,
    "rows.u8": 48,
    "electric.i8": 8,
    "core-mask.u8": 1,
    "reverse.u8": 3,
    "ports.u8": 3,
    "neighbors.u32": 12,
}


def journal(archive, folder, m):
    path = archive / m["journal"]
    require(digest(path) == m["files"][m["journal"]]["sha256"], "Bad journal")
    n = m["owners"]
    keys = np.memmap(folder / "keys.u64", mode="r", dtype="<u8")
    rows = np.memmap(folder / "rows.u8", mode="r", dtype="u1", shape=(n, 48))
    core = np.memmap(folder / "core-mask.u8", mode="r", dtype="u1")
    require(len(keys) == n and np.all(keys[1:] > keys[:-1]), "Address ordering")
    a = np.full(n, 65535, dtype="<u2")
    loads = np.zeros(3, dtype=np.int64)
    first = []
    for k, v, t in packed_blocks(path, m["origin_count"]):
        ix = keys.searchsorted(k)
        require(
            np.all(keys[ix] == k) and np.all(core[ix] == 1), "Unreported journal origin"
        )
        require(
            np.all((v >= 0) & (v <= m["last_exact_version"]))
            and np.all((t // 4 < 3) | ((t // 4 == 3) & (v == 0))),
            "Invalid arrival",
        )
        require(np.all(t % 4 == rows[ix, 0]), "Initial load mismatch")
        a[ix] = 4 * v + t // 4
        loads += np.bincount(t % 4, minlength=3)
        first.extend(map(int, k[v == 0]))
    require(
        first == [CENTER]
        and a[keys.searchsorted(CENTER)] == 3
        and np.count_nonzero(a != 65535) == m["origin_count"],
        "Missing or duplicate arrivals",
    )
    return a, dict(
        journal_sha256=digest(path),
        home=CENTER,
        first_arrivals=int(loads.sum()),
        initial_loads=loads.tolist(),
        through=int(m["last_exact_version"]),
        closure_certified=m["closure_certified"],
        reporting_without_arrival=int(m["reporting_owners"] - loads.sum()),
        arrival_table_sha256=sha256(a).hexdigest(),
    )


def export(folder, m, a, facts, out):
    out.mkdir(exist_ok=True, parents=True)
    n = m["owners"]
    keys = np.memmap(folder / "keys.u64", mode="r", dtype="<u8")
    hashes = {}
    for name, width in WIDTHS.items():
        with (folder / name).open("rb") as f:
            hashes[name] = [
                sha256(f.read(BLOCK * width)).hexdigest() for i in range(0, n, BLOCK)
            ]
            require(not f.read(1), "Bad width")
    packed = []
    for j, start in enumerate(range(0, n, CHUNK)):
        block = a[start : start + CHUNK]
        delta = np.diff(block, prepend=np.uint16(0)).astype("<u2")
        data = gzip.compress(delta.tobytes(), compresslevel=6, mtime=0)
        require(
            np.array_equal(
                np.cumsum(
                    np.frombuffer(gzip.decompress(data), dtype="<u2"), dtype="<u2"
                ),
                block,
            ),
            "Journal round trip",
        )
        (out / f"{j}.bin").write_bytes(data)
        packed.append(sha256(delta).hexdigest())
    result = dict(
        schema="oph.observer-directory.v1",
        run=RUN,
        release=RELEASE,
        manifest_sha256=PIN,
        owners=n,
        reporting=m["reporting_owners"],
        block=BLOCK,
        chunk=CHUNK,
        first=keys[::BLOCK].tolist(),
        widths=WIDTHS,
        blocks=hashes,
        arrivals=packed,
        **facts,
    )
    (out / "index.json").write_text(
        json.dumps(result, separators=(",", ":"), sort_keys=True) + "\n"
    )
    print("directory", digest(out / "index.json"))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    inputs(p)
    p.add_argument("--directory", type=Path)
    opt = p.parse_args()
    folder = opt.material or opt.archive / RUN / "material"
    m = check(opt.archive, folder)
    a, facts = journal(opt.archive, folder, m)
    opt.scratch.mkdir(exist_ok=True, parents=True)
    a.tofile(opt.scratch / "arrivals.u16")
    record(
        HERE / "journal.json",
        dict(manifest_sha256=PIN, run=RUN, release=RELEASE, **facts),
        opt.verify,
    )
    print(facts, flush=True)
    if opt.directory:
        export(folder, m, a, facts, opt.directory)
