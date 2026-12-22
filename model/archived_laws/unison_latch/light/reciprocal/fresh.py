"""Six new ordinary L1 Latch deliveries."""

from concurrent.futures import ProcessPoolExecutor
import gzip
import json
from pathlib import Path
import sys
import numpy as np

from ....unison_reply import packet
from ..refinement import acquire as A, later

HERE = Path(__file__).parent
SEEDS = range(202612925, 202612931)
name = A.name


def paths(phase):
    return HERE / (phase + ".json.gz"), HERE / (phase + ".npz")


def pins(phase):
    return dict(
        phase=phase,
        previous=later.pins("repeat"),
        inputs={p: packet.digest(HERE / p) for p in ("RETURN_PLAN.md", "fresh.py")},
    )


def arms(phase):
    if phase != "fresh":
        raise ValueError("campaign")
    for seed in SEEDS:
        yield seed, 0, -1, 0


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


def load(phase="fresh"):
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
    generate(Path(sys.argv[1]), "fresh")
