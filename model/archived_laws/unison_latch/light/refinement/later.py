"""L1 interventions after the opening. Consent, alternate order and all seals."""

from pathlib import Path
import gzip
import json
import sys
import numpy as np
from concurrent.futures import ProcessPoolExecutor

from . import acquire as A
from ... import law
from ....unison_reply import packet

SEED = 202612905
CASES = (
    (0, 68, -1),
    (0, 68, 1),
    (1, 68, 0),
    (2, 68, 0),
    (3, 68, 0),
    (1, 64, 0),
    (2, 66, 0),
    (2, 75, 0),
)
REPEAT = (
    (202612903, 68),
    (202612904, 69),
    (202612906, 77),
    (202612907, 64),
    (202612907, 68),
)
HERE = A.HERE
name = A.name
paths = A.paths


class Exchange(A.Offers):
    def __init__(self, case):
        seed, w, edge, sign = case
        super().__init__((seed, edge, sign), 1)
        self.swap = w

    def normal(self, *, size):
        x = super().normal(size=size)
        if size == (2, 120) and self.swap == self.writes:
            e = self.arm[1]
            x[:, e] = x[::-1, e].copy()
        return x


def pins(phase):
    return dict(
        parent=A.pins("aperture"),
        reference=packet.digest(A.paths("aperture")[0]),
        plan=packet.digest(
            HERE / ("LATER_PLAN.md" if phase == "later" else "REPEAT_PLAN.md")
        ),
        driver=packet.digest(Path(__file__)),
    )


def arms(phase):
    if phase == "repeat":
        return ((seed, 3, e, 0) for seed, e in REPEAT)
    if phase != "later":
        raise ValueError("campaign")
    return iter(CASES)


def batch(folder, pool, phase):
    yield from pool.map(execute, [(folder, arm, 1) for arm in arms(phase)])


def execute(job):
    folder, arm, level = job
    n = 20 * 4**level
    key = name(arm)
    if len(arm) == 3:
        arm = (SEED, *arm)
    opening = arm[0]

    def source(seed):
        if seed == opening:
            return Exchange(arm)
        if seed == [opening, 638]:
            return np.random.default_rng(seed)
        raise ValueError("stream")

    actual = law.settle(level, opening, folder, source=source)
    replay = law.simulate(level, opening, source=source, late=True)
    full = packet.full_digest(actual)
    if full != packet.full_digest(replay) or actual[0] != replay[0]:
        raise ValueError(("schedule", key))
    law.audit(*actual)
    info, tape, hand, seal = law.deliver(*actual, 0)
    if "seed" in info:
        raise ValueError("private data")
    seals = [seal]
    for site in range(1, n):
        i, t, h, s = law.deliver(*actual, site)
        if (
            info != i
            or s["active_sha256"] != seal["active_sha256"]
            or not np.array_equal(h, hand)
            or set(t) != set(tape)
            or any(not np.array_equal(tape[c], t[c]) for c in t)
        ):
            raise ValueError(("agreement", key, site))
        seals.append(s)
    terminal = actual[2]["hand"][actual[2]["seal"] - 1, np.arange(n)]

    meta = dict(
        probe=None,
        law=actual[0]["law"],
        info=info,
        full=full,
        seals=seals,
        terminal=terminal.tolist(),
    )
    return key, meta, dict(hand=hand, **tape)


def generate(repo, phase="later"):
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


def load(phase="later"):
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
        if row["law"] != law.LAW or info["level"] != 1:
            raise ValueError("wrong law or level")
        stop = start + info["passes"]
        tape = {k: v[start:stop] for k, v in data.items()}
        h = tape.pop("hand")
        A.verify(row, tape, h)
        yield arm, row["probe"], (info, tape, h)
        start = stop
    if any(len(v) != start for v in data.values()):
        raise ValueError("surplus rows")


if __name__ == "__main__":
    generate(Path(sys.argv[1]))
    generate(Path(sys.argv[1]), "repeat")
