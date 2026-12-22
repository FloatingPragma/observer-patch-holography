"""Two tests at later writes using the existing L1 address coupling."""

from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import gzip
import json
import sys

import numpy as np

from ....unison_reply import front, packet
from ....unison_loom import reader
from ..refinement import acquire as A, chart, read
from . import acquire as W, matched

HERE = W.HERE
BOOK, DATA = W.paths("paths")
name = A.name
paths = W.paths


def candidates(info, t, w):
    mesh = reader.layout(info)
    a, b = mesh.pair.T
    visits = t["lab"][w - 1]
    slot = (visits[a] == b[:, None]).argmax(axis=1)
    code = read.words(info)[w - 1, a, slot]
    odd = (code // 27 + code // 9 % 3) % 2 == 1
    if w == 4:
        return np.flatnonzero(odd & (slot == 2) & (visits[b, 2] == a)).tolist()
    if w != 5:
        raise ValueError(w)
    # Propagate addresses, never gains, through the local appointment order.
    m = chart.maps(info)
    theta = m["angle"][:, m["edges"]].min(axis=2)
    ids = {tuple(row): k for k, row in enumerate(mesh.pair)}
    eligible = set()
    past = [set() for _ in info["faces"]]
    for x, y in front._contacts(visits):
        k = ids[(x, y)]
        before = past[x] | past[y]
        eligible.update(q for q in before if theta[q, k] >= np.deg2rad(41))
        if odd[k]:
            before.add(k)
        past[x] = past[y] = before
    return sorted(eligible)


def controls():
    return {a[0]: trial for a, trial in W.load("opening") if a[2] < 0}


def arms(phase):
    if phase != "paths":
        raise ValueError(phase)
    for seed, (i, t, _) in controls().items():
        for w in (4, 5):
            for e in candidates(i, t, w):
                yield seed, w, e, 0


def pins(phase):
    return dict(
        prior=matched.pins("addressed"),
        files={
            s: packet.digest(W.HERE / s)
            for s in (
                "PATH_PLAN.md",
                "paths.py",
                "moving.py",
                "../refinement/chart.py",
                "../../../unison_reply/front.py",
            )
        },
    )


def batch(folder, pool, phase):
    refs = controls()
    jobs = [(folder, arm, refs[arm[0]][2] != 0) for arm in arms(phase)]
    print(len(jobs), "cases", flush=True)
    yield from pool.map(matched.execute, jobs)


def generate(repo, phase="paths"):
    book, path = paths(phase)
    meta = pins(phase)
    rows = {}
    parts = {}
    with packet.collider(repo) as folder, ProcessPoolExecutor(max_workers=4) as pool:
        for key, row, tape in batch(folder, pool, phase):
            rows[key] = row
            for label, array in tape.items():
                parts.setdefault(label, []).append(array)
            if len(rows) % 4 == 0:
                print(len(rows), "settled", flush=True)
    if meta != pins(phase):
        raise ValueError("changed inputs")
    arrays = {k: np.concatenate(v, axis=0) for k, v in parts.items()}
    if path.exists() or book.exists():
        with np.load(path, allow_pickle=False) as ref:
            if set(ref.files) != set(arrays):
                raise ValueError("channels")
            for k, v in arrays.items():
                np.testing.assert_array_equal(ref[k], v, strict=True)
        if json.loads(gzip.decompress(book.read_bytes())) != dict(
            **meta, file=packet.digest(path), cases=rows
        ):
            raise ValueError("receipt")
    else:
        np.savez_compressed(path, **arrays)
        data = dict(**meta, file=packet.digest(path), cases=rows)
        book.write_bytes(
            gzip.compress(json.dumps(data, separators=(",", ":")).encode(), mtime=0)
        )
    print(len(rows), "settled", len(arrays["hand"]), "writes")


def load(phase="paths"):
    book, path = paths(phase)
    header = json.loads(gzip.decompress(book.read_bytes()))
    rows = header.pop("cases")
    specs = list(arms(phase))
    if header != dict(**pins(phase), file=packet.digest(path)) or list(rows) != list(
        map(name, specs)
    ):
        raise ValueError("protocol")
    with np.load(path, allow_pickle=False) as stored:
        data = dict(stored)
    start = 0
    for arm in specs:
        row = rows[name(arm)]
        info = row["info"]
        if row["law"] != A.law.LAW or info["level"] != 1:
            raise ValueError("wrong law or level")
        stop = start + info["passes"]
        tape = {k: v[start:stop] for k, v in data.items()}
        h = tape.pop("hand")
        A.verify(row, tape, h)
        yield arm, (info, tape, h)
        start = stop
    if any(len(v) != start for v in data.values()):
        raise ValueError("surplus rows")


if __name__ == "__main__":
    generate(Path(sys.argv[1]))
