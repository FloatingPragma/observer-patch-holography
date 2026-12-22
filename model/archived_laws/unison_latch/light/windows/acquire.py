"""Settlements of the registered, control-selected L1 pulse survey."""

from concurrent.futures import ProcessPoolExecutor
import gzip
import json
from pathlib import Path
import sys
import numpy as np

from ....unison_loom import reader
from ....unison_reply import packet
from ..refinement import acquire as A, later, read

HERE = Path(__file__).parent
SEEDS = range(202612913, 202612919)
PHASES = ("opening", "late")
name = A.name


def paths(phase):
    return HERE / (phase + ".json.gz"), HERE / (phase + ".npz")


def pins(phase):
    header = dict(
        phase=phase,
        previous=later.pins("repeat"),
        inputs={
            p: packet.digest(HERE / p)
            for p in ("PLAN.md", "acquire.py", "../refinement/read.py")
        },
    )
    if phase == "late":
        header["controls"] = packet.digest(paths("opening")[0])
    return header


def select(i, t):
    """Choose exchanges using appointment and load words in the control only."""
    if i["passes"] < 2:
        return
    left, right = reader.layout(i).pair.T
    words = read.words(i)
    for w in (2, 3):
        if i["passes"] < w:
            continue
        peers = t["lab"][w - 1]
        both = (peers[left, 2] == right) & (peers[right, 2] == left)
        code = words[w - 1, left, 2]
        odd = (code // 27 + code // 9 % 3) % 2 == 1
        for e in np.flatnonzero(both & odd):
            yield w, int(e)


def arms(phase):
    if phase == "opening":
        for seed in SEEDS:
            yield seed, 0, -1, 0
            for e in (43, 10, 20):
                for sign in (-1, 1):
                    yield seed, 0, e, sign
    elif phase == "late":
        for (seed, _, e, _), (i, t, _) in load("opening"):
            if e == -1:
                for w, contact in select(i, t):
                    yield seed, w, contact, 0
    else:
        raise ValueError("phase")


def batch(folder, pool, phase):
    jobs = list(arms(phase))
    print(len(jobs), "cases", flush=True)
    yield from pool.map(later.execute, [(folder, job, 1) for job in jobs])


def generate(repo, phase):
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


def load(phase):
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
    for phase in PHASES:
        generate(Path(sys.argv[1]), phase)
