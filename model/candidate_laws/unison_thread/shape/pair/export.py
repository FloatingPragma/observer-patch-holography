"""Verify the 1,216 original repairs before reducing their four deliveries."""

import io
import json
import lzma
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

from ... import law, run
from ...pair_motion import packet
from ...pair_motion import settle as s

HERE = Path(__file__).parent
FILE = HERE / "opening.npz.xz"
SECTIONS = ("free", "all", "reverse")
LIMIT = 6


def pull(task):
    src, case = task
    if case["files"] != {f: s.digest(src / f) for f in run.booking.FILES}:
        raise ValueError("file mismatch")
    log = json.loads((src / "home.json").read_bytes())
    with np.load(src / "pass.npz") as tape, np.load(src / "versions.npz") as book:
        sample = log, dict(tape), dict(book)
    law.audit(*sample)
    first = None
    for h, expected in zip(s.RECEIVERS, case["seals"], strict=True):
        info, tape, _, seal = law.deliver(*sample, h)
        if (
            "seed" in info
            or "prepared" in info
            or expected != seal
            or seal["receiver"] != h
            or seal["active_sha256"] != case["seals"][0]["active_sha256"]
            or info["passes"] != case["writes"]
            or info["strict_repairs"] != case["strict"]
            or case["strict"] != 11
            or case["writes"] < 2
        ):
            raise ValueError("unexpected receipt")
        if first is None:
            first = info, tape
        else:
            if info != first[0]:
                raise ValueError("words disagree")
            for key in ("lo", "hi", "rate", "lab", "close"):
                np.testing.assert_array_equal(tape[key], first[1][key], strict=True)
    info, tape = first
    n = min(LIMIT, info["passes"])
    if (
        info["level"] != 1
        or info["faces"] != packet.sphere.sphere(1).tolist()
        or info["neighbors"] != packet.sphere.adjacency(packet.sphere.sphere(1))
    ):
        raise ValueError("wrong surface")

    def pad(x):
        if len(x) >= LIMIT:
            return x[:LIMIT]
        out = np.zeros((LIMIT, *x.shape[1:]), dtype=x.dtype)
        out[: len(x)] = x
        return out

    words = packet.sphere._codes(info).reshape(80, -1, 3).transpose(1, 0, 2)
    return dict(
        n=n,
        opening=tape["lo"][0] - tape["hi"][0],
        words=pad(words).astype(np.uint8),
        lab=pad(tape["lab"]).astype(np.uint8),
        rate=pad(tape["rate"]),
        close=pad(tape["close"])[: LIMIT - 1],
        wins=pad(tape["lo"] > tape["hi"]),
    )


def pinned(section):
    manifest = packet.VIEW / section / "manifest.json"
    hashes = json.loads((manifest.parent / "hashes.json").read_bytes())
    m = json.loads(manifest.read_bytes())
    if (
        s.digest(manifest) != hashes["manifest.json"]
        or any(m[k] != v for k, v in s.pin(section).items())
        or list(m["cases"]) != list(s.book(section))
    ):
        raise ValueError("wrong selection")
    return m["cases"], s.digest(manifest)


def export(root):
    jobs = []
    for section in SECTIONS:
        cases, digest = pinned(section)
        if s.digest(root / section / "manifest.json") != digest:
            raise ValueError("manifest changed")
        jobs.extend((root / section / key, row) for key, row in cases.items())
    with ProcessPoolExecutor(max_workers=2) as pool:
        rows = list(pool.map(pull, jobs, chunksize=4))
    buf = io.BytesIO()
    np.savez(buf, **{k: np.stack([row[k] for row in rows]) for k in rows[0]})
    FILE.write_bytes(lzma.compress(buf.getvalue()))
    print(len(rows), FILE.stat().st_size, s.digest(FILE))


if __name__ == "__main__":
    export(Path(sys.argv[1]))
