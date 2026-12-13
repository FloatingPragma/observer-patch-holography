"""Compress and cross-check the seven independent receiver prefixes."""

from hashlib import file_digest, sha256
from pathlib import Path
import gzip
import json
import sys
from concurrent.futures import ThreadPoolExecutor

import numpy as np

FIELDS = np.dtype([("key", "<u8"), ("step", "<u4"), ("code", "u1")])
CENTRE = 1597151118


def digest(path):
    with path.open("rb") as f:
        return file_digest(f, "sha256").hexdigest()


def pack(path):
    keys = np.memmap(path, mode="r", dtype=FIELDS)
    hist = np.loadtxt(path.with_suffix(".tsv"), dtype=np.int64)
    assert np.array_equal(hist[:, 0], np.arange(len(hist)))
    assert np.all(hist[:, 1:].sum(axis=1) > 0)
    assert hist[:, 1:].sum() == len(keys)
    data = path.with_suffix(".npz")
    views = path.with_suffix(".tsv.gz")
    views.write_bytes(gzip.compress(path.with_suffix(".tsv").read_bytes(), mtime=0))
    deposits = np.diff(keys["key"], prepend=np.uint64(0))
    assert (deposits[1:] > 0).all()
    versions = keys["step"].view("<i4")
    steps = np.diff(versions, prepend=np.int32(0))
    h = sha256()
    for i in range(0, len(keys), 1 << 19):
        block = keys[i : i + (1 << 19)]
        a = np.empty(
            len(block), dtype=[("k", "<u8"), ("v", "<u4"), ("l", "u1"), ("p", "u1")]
        )
        a["k"] = block["key"]
        a["v"] = block["step"]
        a["l"] = block["code"] % 4
        a["p"] = block["code"] // 4
        h.update(a.tobytes())
    np.savez_compressed(
        data, offset_delta=deposits, version_delta=steps, port_and_load=keys["code"]
    )
    return dict(
        receiver=int(path.stem),
        origins=len(keys),
        productive_ticks=len(hist) - 1,
        raw_origin_rows_sha256=h.hexdigest(),
        journal_sha256=digest(data),
        histogram_sha256=digest(views),
    )


def run(folder):
    paths = sorted(folder.glob("*.bin"))
    assert len(paths) == 7
    pairs = np.concatenate(
        [
            np.atleast_2d(
                np.loadtxt(p.with_suffix(".csv"), delimiter=",", dtype=np.int64)
            )
            for p in paths
        ]
    )
    times = {(a, b): t for a, b, t, _, _ in pairs}
    loads = {b: value for _, b, _, _, value in pairs}
    assert len(times) == 49
    for a, b, t, port, load in pairs:
        assert (
            times[b, a] == t
            and loads[b] == load
            and (port == 3) == (a == b) == (t == 0)
        )
    (folder / "exchanges.json").write_text(
        json.dumps(
            dict(
                columns=[
                    "receiver",
                    "origin",
                    "local_record",
                    "ingress",
                    "initial_load",
                ],
                rows=pairs.tolist(),
            ),
            indent=2,
        )
        + "\n"
    )
    with ThreadPoolExecutor(max_workers=7) as pool:
        records = list(pool.map(pack, paths))
    summary = dict(records=records, exchanges_sha256=digest(folder / "exchanges.json"))
    (folder / "histories.json").write_text(json.dumps(summary, indent=2) + "\n")


if __name__ == "__main__":
    run(Path(sys.argv[1]))
