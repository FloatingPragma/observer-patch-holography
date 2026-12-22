"""New 320-home controls. Keep paired experiments separate."""

from pathlib import Path
import gzip
import json
import sys
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from . import acquire as A
from ....unison_reply import packet

BOOK, DATA = A.paths("holdout")
name = A.name
paths = A.paths


def arms(phase):
    if phase != "holdout":
        raise ValueError("phase")
    for s in (202612911, 202612912):
        for e, d in ((-1, 0), (66, -1), (66, 1), (72, -1), (72, 1)):
            yield s, e, d


def pins(phase):
    return dict(
        base=A.pins("fine"),
        driver=packet.digest(Path(__file__)),
        plan=packet.digest(A.HERE / "CONE_PLAN.md"),
    )


def batch(folder, pool, phase):
    yield from pool.map(A.execute, [(folder, arm, 2) for arm in arms(phase)])


def generate(repo, phase="holdout"):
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


def trials(phase="holdout"):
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
        if row["law"] != A.law.LAW or info["level"] != 2:
            raise ValueError("wrong law or level")
        stop = start + info["passes"]
        tape = {k: v[start:stop] for k, v in data.items()}
        h = tape.pop("hand")
        A.verify(row, tape, h)
        yield arm, (info, tape, h)
        start = stop
    if any(len(v) != start for v in data.values()):
        raise ValueError("surplus rows")


def load():
    for (seed, e, _), trial in trials():
        if e == -1:
            yield seed, trial


if __name__ == "__main__":
    generate(Path(sys.argv[1]))
