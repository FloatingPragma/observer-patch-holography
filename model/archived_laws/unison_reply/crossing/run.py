"""Run the full, unchanged Reply law with controlled opening and hand draws."""

from concurrent.futures import ProcessPoolExecutor
from hashlib import sha256
import json
from pathlib import Path
import sys
from types import SimpleNamespace
from unittest.mock import patch

import numpy as np

from .. import law, packet, prefix, records
from .predict import EDGES, HERE, N, ROWS, SEED

DATA = HERE / "delivered.npz"
BOOK = HERE / "manifest.json"
HOMES = [0, 19, 10, 11, 12, 16, 7]


class Draws:
    """Supply inputs only. All sign selection, sorting and transport stay in Reply."""

    def __init__(self, row, trial):
        self.row, self.trial = row, trial
        self.random = SimpleNamespace(default_rng=self.start)
        self.started = []
        self.hand_sizes = []
        self.steps = []

    def __getattr__(self, key):
        return getattr(np, key)

    def start(self, seed):
        owner = self
        if seed == SEED:
            if len(self.started) not in (0, 2):
                raise ValueError("unexpected opening")
            self.started.append(seed)
            self.steps.append(0)

            class Offers(np.random.Generator):
                def normal(self, *, size):
                    x = super().normal(size=size)
                    if size == (2, 30):
                        owner.steps[-1] += 1
                        if owner.steps[-1] == 3 and owner.row is not None:
                            # Reply exchanges the pair on edge 10 after the draw.
                            target = np.array(ROWS[owner.row][1:]) * np.pi
                            target[0] *= -1
                            mean = x[:, EDGES].mean(axis=0)
                            delta = target / np.sqrt(2)
                            x[:, EDGES] = np.stack([mean + delta, mean - delta])
                    elif size not in (30, (12, 4)):
                        raise ValueError("unexpected instrument")
                    return x

            return Offers(np.random.default_rng(seed).bit_generator)
        if seed != [SEED, 638] or len(self.started) not in (1, 3):
            raise ValueError("unexpected hand stream")
        self.started.append(seed)
        self.hand_sizes.append([])
        if self.row is not None:
            key = [SEED, 20261220, 73, list(ROWS).index(self.row), self.trial]
            fresh = np.random.default_rng(key)

        class Hand(np.random.Generator):
            def random(self, size):
                draws = super().random(size)
                counts = owner.hand_sizes[-1]
                counts.append(size)
                if owner.row is not None:
                    t = len(counts)
                    if t in (2, 3):
                        if size != {2: 9, 3: 3}[t]:
                            raise ValueError("changed activation")
                        draws[5 if t == 2 else 1] = fresh.random()
                    elif t == 12:
                        draws[:] = fresh.random(size)
                return draws

        return Hand(np.random.default_rng(seed).bit_generator)


def execute(job):
    base, row, j = job
    inp = Draws(row, j)
    phase = (10, np.pi) if row and ROWS[row][0] else None
    # Only this module's NumPy name is scoped to the two input streams.
    with patch.object(law, "np", inp):
        meta, arr = packet.settle(
            base, SEED, phase=phase, exchange=(3, 9, 10), extra=HOMES[2:]
        )
    if inp.steps != [meta["writes"]] * 2 or len(inp.started) != 4:
        raise ValueError("missing replay")
    if inp.hand_sizes[0] != inp.hand_sizes[1]:
        raise ValueError("changed hand addressing")
    verify(meta, arr, row)
    return meta, arr


def verify(meta, arr, row):
    info = json.loads(arr["info"].item())
    t = info["passes"]
    seals = meta["seals"]
    if (
        "seed" in info
        or meta["law"] != law.LAW
        or t != meta["writes"]
        or [s["receiver"] for s in seals] != HOMES
        or len({s["active_sha256"] for s in seals}) != 1
        or any(s["last_repair"] != t for s in seals)
    ):
        raise ValueError("bad seal")
    records.verify(info, arr, arr["hand"])
    required = {2: [0, 4, 5, 6, 8, 11, 16, 17, 18], 3: [5, 12, 19]}
    for when, sites in required.items():
        if np.flatnonzero(arr["hand"][when - 1]).tolist() != sites:
            raise ValueError("wrong hand draw")
    if row is not None:
        measured = (arr["lo"][2, EDGES] - arr["hi"][2, EDGES]) / np.sqrt(12)
        np.testing.assert_allclose(
            measured, np.pi * np.array(ROWS[row][1:]), rtol=0, atol=1e-12
        )


def identity(base):
    """Without the controllers every delivered column must equal the old archive."""
    _, a = execute((base, None, None))
    info, tape, h = prefix.load()["zero"]
    if json.loads(a["info"].item()) != info:
        raise ValueError("different control")
    for k, x in dict(**tape, hand=h).items():
        np.testing.assert_array_equal(a[k], x, strict=True)


def digest(arr):
    h = sha256()
    for k, x in sorted(arr.items()):
        h.update(str((k, x.dtype.str, x.shape)).encode())
        h.update(x.tobytes())
    return h.hexdigest()


def pins():
    return dict(
        **packet.pin(),
        source=packet.digest(prefix.BOOK),
        auxiliary={
            k: packet.digest(HERE / k)
            for k in ("PLAN.md", "predict.py", "predictions.json", "run.py")
        },
        service=packet.digest(packet.HERE / "packet.py"),
        rows=list(ROWS),
        n=N,
        seed=SEED,
        homes=HOMES,
    )


def run(repo, workers=3):
    by_record, trials, arrays = {}, [], {}
    with packet.collider(repo) as base:
        identity(base)
        jobs = [(base, row, j) for row in ROWS for j in range(N)]
        with ProcessPoolExecutor(max_workers=workers) as executor:
            for count, (meta, arr) in enumerate(executor.map(execute, jobs), 1):
                key = digest(arr)
                if key not in by_record:
                    arrays.update({key + "_" + k: v for k, v in arr.items()})
                    by_record[key] = meta
                elif by_record[key] != meta:
                    # Delivery-only signs can differ for the same active series.
                    key = key + "-" + meta["full"]
                    if key in by_record and by_record[key] != meta:
                        raise ValueError("changed seals")
                    arrays.update({key + "_" + k: v for k, v in arr.items()})
                    by_record[key] = meta
                trials.append(key)
                if count % 48 == 0:
                    print(count, "full settlements with replay", flush=True)
    packet.save(BOOK, DATA, dict(**pins(), cases=by_record, trials=trials), arrays)


def load():
    meta = json.loads(BOOK.read_bytes())
    trials = meta.pop("trials")
    cases = meta.pop("cases")
    if meta != dict(**pins(), file=packet.digest(DATA)):
        raise ValueError("changed experiment")
    if len(trials) != len(ROWS) * N or set(trials) != set(cases):
        raise ValueError("panel changed")
    cache = {}
    with np.load(DATA, allow_pickle=False) as f:
        for count, key in enumerate(trials):
            row = list(ROWS)[count // N]
            if key not in cache:
                arr = {
                    k[len(key) + 1 :]: f[k] for k in f.files if k.startswith(key + "_")
                }
                if digest(arr) != key.split("-")[0]:
                    raise ValueError("different record")
                cache[key] = arr
            arr = cache[key]
            verify(cases[key], arr, row)
            tape = {k: arr[k] for k in ("lab", "lo", "hi", "close", "rate")}
            yield row, count % N, key, json.loads(arr["info"].item()), tape, arr["hand"]


if __name__ == "__main__":
    run(Path(sys.argv[1]))
