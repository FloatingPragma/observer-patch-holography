"""Complete, independently initialized and sealed L0 runs for the Knot comparison."""

from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache
from hashlib import sha256
from pathlib import Path
import gzip
import json
import sys

import numpy as np
from ..chime import ports, sphere, delivery
from ..unison import versions
from ..unison_thread.law import trigger
from ..unison_reply import packet
from ..unison_relay.elapsed import circle_runs
from ..unison_relay.bell.certificate import AXES
from . import law, predict, records

HERE = Path(__file__).parent
BOOK, DATA = HERE / "receipts.json.gz", HERE / "deliveries.npz"
SEED = 202612593


def cases():
    for s in range(202612576, 202612608):
        yield f"open-{s}", s, -1, 0
    for group, count in enumerate((128, 2048, 256)):
        for k in range(count):
            yield f"{group}-{k}", SEED, group, k


@lru_cache(maxsize=1)
def banks():
    # A separate path calibration is fixed across trials before any choice.
    ref = next(a for k, a in circle_runs.load() if k == str(SEED))
    bases = predict.directions(ref)
    h = np.array([[1, 1], [1, -1]]) / np.sqrt(2)
    left, right = [], []
    for x, y, z in ports.N[AXES]:
        v = np.array([1 + z, x + 1j * y]) / np.sqrt(2 * (1 + z))
        left.append(bases[12] @ v)
        right.append(bases[3] @ h @ v.conj())
    return {12: np.stack(left), 3: np.stack(right)}


def rng(group, k, site):
    return np.random.default_rng([202612611, group, k, site])


class Draws:
    def __init__(self, group, k):
        self.first = np.random.default_rng([SEED, 638])
        self.later = rng(group, k, 0)

    def random(self, n):
        if self.first is None:
            return self.later.random(n)
        data = self.first.random(n)
        self.first = None
        return data


def settings(group, k):
    if group == -1:
        return {}
    arrays = banks()

    def source(seed):
        if seed == SEED:
            return np.random.default_rng(SEED)
        if seed == [SEED, 638]:
            return Draws(group, k)
        raise ValueError("draw stream")

    def choose(write, site):
        if write == 2 and site in arrays:
            return arrays[site][rng(group, k, site).integers(6)]

    return dict(source=source, instrument=choose if group else None, control=group == 2)


def execute(job):
    folder, key, seed, group, k = job
    actual = law.settle(0, seed, folder, **settings(group, k))
    replay = law.simulate(0, seed, late=True, **settings(group, k))
    full = packet.full_digest(actual)
    if full != packet.full_digest(replay) or actual[0] != replay[0]:
        raise ValueError(("schedule", key))
    law.audit(*actual)
    info, tape, hand, seal = law.deliver(*actual, 0)
    if "seed" in info:
        raise ValueError("private data")
    seals = [seal]
    for site in range(1, 20):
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
    terminal = actual[2]["hand"][actual[2]["seal"] - 1, np.arange(20)]
    meta = dict(
        law=actual[0]["law"],
        info=info,
        full=full,
        seals=seals,
        terminal=terminal.tolist(),
    )
    return key, meta, dict(hand=hand, **tape)


def pins():
    return dict(
        collider=packet.run.booking.KERNEL,
        kernel=packet.run.KERNEL_HASH,
        numpy=np.__version__,
        calibration=packet.digest(circle_runs.BOOK),
        files={
            name: packet.digest(HERE / name)
            for name in (
                "law.py",
                "memory.py",
                "records.py",
                "predict.py",
                "runs.py",
                "PLAN.md",
                "../unison_relay/bell/certificate.py",
                "../unison_reply/law.py",
                "../unison_reply/records.py",
                "../unison/versions.py",
                "../unison_spindle/law.py",
                "../unison_spindle/repair.mjs",
                "../unison_weave/law.py",
                "../unison_loom/connection.py",
                "../chime/sphere.py",
                "../chime/ports.py",
            )
        },
    )


def generate(repo):
    meta = pins()
    rows = {}
    parts = {}
    banks()
    with packet.collider(repo) as folder, ProcessPoolExecutor(max_workers=6) as pool:
        for key, row, tape in pool.map(
            execute, [(folder, *case) for case in cases()], chunksize=4
        ):
            rows[key] = row
            for label, array in tape.items():
                parts.setdefault(label, []).append(array)
            if len(rows) % 256 == 0:
                print(len(rows), "settled", flush=True)
    if meta != pins():
        raise ValueError("changed inputs")
    arrays = {k: np.concatenate(v, axis=0) for k, v in parts.items()}
    if DATA.exists() or BOOK.exists():
        with np.load(DATA, allow_pickle=False) as ref:
            if set(ref.files) != set(arrays):
                raise ValueError("channels")
            for k, v in arrays.items():
                np.testing.assert_array_equal(ref[k], v, strict=True)
        if json.loads(gzip.decompress(BOOK.read_bytes())) != dict(
            **meta, file=packet.digest(DATA), cases=rows
        ):
            raise ValueError("receipt")
    else:
        np.savez_compressed(DATA, **arrays)
        data = dict(**meta, file=packet.digest(DATA), cases=rows)
        BOOK.write_bytes(
            gzip.compress(json.dumps(data, separators=(",", ":")).encode(), mtime=0)
        )
    print(len(rows), "settled", len(arrays["hand"]), "writes")


@lru_cache(maxsize=None)
def routes(site):
    info = dict(neighbors=sphere.adjacency(sphere.sphere(0).tolist()))
    info["flood"] = sphere._flood(info["neighbors"])
    local = [dict(home=a, neighbors=r) for a, r in enumerate(info["neighbors"])]
    return delivery.receive(info, local, site)[1]


def verify(row, tape, h):
    info = row["info"]
    T = info["passes"]
    if "seed" in info or len(row["seals"]) != 20 or len(row["terminal"]) != 20:
        raise ValueError("receipt shape")
    with versions.active_reads(trigger):
        records.verify(info, tape, h)
        root = records.replay(info, tape, h, sphere._codes(info).reshape(20, T, 3)).root
    digest = sha256(root.tobytes()).hexdigest()
    for a, s in enumerate(row["seals"]):
        paths = routes(a)
        if (
            s["receiver"] != a
            or s["active_sha256"] != digest
            or s["last_repair"] != T
            or s["last_receipt"] != T + paths[-1][1]
            or s["seal"] != s["last_receipt"] + 1
        ):
            raise ValueError("invalid receipt")
        versions.check_seal(
            paths,
            T,
            a,
            root[a],
            digest,
            row["terminal"][a],
            np.frombuffer(bytes.fromhex(s["local_sha256"]), dtype="u1"),
        )


def load():
    header = json.loads(gzip.decompress(BOOK.read_bytes()))
    rows = header.pop("cases")
    if header != dict(**pins(), file=packet.digest(DATA)) or list(rows) != [
        k for k, *_ in cases()
    ]:
        raise ValueError("protocol")
    with np.load(DATA, allow_pickle=False) as stored:
        data = dict(stored)
    offset = 0
    for name, _, g, k in cases():
        row = rows[name]
        if row["law"] != (law.CONTROL if g == 2 else law.LAW):
            raise ValueError("wrong law")
        i = row["info"]
        end = offset + i["passes"]
        tape = {k: v[offset:end] for k, v in data.items()}
        h = tape.pop("hand")
        verify(row, tape, h)
        yield name, g, k, (i, tape, h)
        offset = end
    if any(offset != len(v) for v in data.values()):
        raise ValueError("extra records")


if __name__ == "__main__":
    generate(Path(sys.argv[1]))
