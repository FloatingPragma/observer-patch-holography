"""Intervene on one unpaired first read and repeat from the opening."""

from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache
import json
from pathlib import Path
import gzip
import sys
import numpy as np

from ..chime import ports
from ..unison_knot import runs, predict
from ..unison_reply import front, packet
from ..unison_loom import reader as field
from . import law, acquire as A

HERE = A.HERE
name = A.name


def isolated(r):
    info, t, h = r
    w = front._words(info)[0]
    tags = list(range(20))
    pair = set()
    for a, b in front._contacts(t["lab"][0]):
        (slot,) = np.flatnonzero(t["lab"][0, a] == b)
        v = int(w[a, slot])
        if v in (22, 58):
            pair.update([tags[a], tags[b]])
        if v // 3 % 3 != v // 27:
            tags[a], tags[b] = tags[b], tags[a]
    return [q for q, u in enumerate(tags) if h[0, q] and u not in pair]


@lru_cache(maxsize=1)
def originals():
    return {
        arm[3]: r for arm, _, r in A.load("fit") if arm[-1] is None and len(r[2]) >= 5
    }


def targets():
    return [(seed, q) for seed, r in originals().items() for q in isolated(r)]


def aligned(info, t, q):
    # The two controls are chosen before the new settlements. Only the
    # first contact words and raw readings enter this analyser calibration.
    m = field.layout(info)
    gain = front._gains(m, front._words(info)[:1], t["lab"][:1])[0].astype(float)
    x, d = (t["lo"][0] + t["hi"][0]) / 2, (t["lo"][0] - t["hi"][0]) / 2
    r = x * x + d * d
    link = field.pulses(ports.H[m.port], d * np.sqrt((1 + 1 / r) / 3))
    turn = field.pulses(ports.H[m.port], d * np.sqrt((1 + (1 - gain**2) / r) / 3))
    z = np.tile(predict._tick() @ predict.native(0), (20, 1))
    for stage in m.visits:
        for e in stage:
            a, b = m.pair[e]
            left = turn[e] @ z[a]
            v = turn[e].conj().T @ z[b]
            if gain[e]:
                left, v = link[e].conj().T @ v, link[e] @ left
            z[a], z[b] = left, v
    ray = z[q] / np.linalg.norm(z[q])
    other = ray.copy()
    other[3:] *= -1
    if abs(np.vdot(ray, other)) > 1e-11:
        raise ValueError("lost balanced blocks")
    return ray, other


class First:
    def __init__(self, seed, idx, probe):
        self.base = np.random.default_rng(seed)
        self.idx, self.probe = idx, probe

    def random(self, n):
        u = self.base.random(n)
        if self.probe is not None:
            u[self.idx] = self.probe
            self.probe = None
        return u


def execute(job):
    folder, arm, idx, ray = job
    phase, seed, site, pol = arm
    key = name(arm)
    probes = (2**-30 if pol == 1 else 1 - 2**-30) if phase == "draw" else None

    def source(s):
        if s == [seed, 638]:
            return First(s, idx, probes)
        if s != seed:
            raise ValueError("source")
        return np.random.default_rng(s)

    def analyser(write, home):
        if (write, home) == (1, site):
            return ray

    actual = law.settle(0, seed, folder, source=source, instrument=analyser)
    replay = law.simulate(0, seed, source=source, instrument=analyser, late=True)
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
        probe=probes,
        law=actual[0]["law"],
        info=info,
        full=full,
        seals=seals,
        terminal=terminal.tolist(),
    )
    return key, meta, dict(hand=hand, **tape)


def pins(phase):
    names = ["CONE_PLAN.md", "cone_runs.py", "fit.json.gz", "../unison_loom/reader.py"]
    if phase == "axis":
        names += ["draw.json.gz", "draw_read.json", "cone_read.py"]
    return dict(
        phase=phase,
        prior=A.pins("fit"),
        files={p: packet.digest(HERE / p) for p in names},
    )


def arms(phase):
    if phase == "draw":
        cases = targets()
    elif phase == "axis":
        cases = [
            (x["seed"], x["site"])
            for x in json.loads((HERE / "draw_read.json").read_bytes())["pairs"]
            if x["outside"]
        ]
    else:
        raise ValueError("phase")
    for seed, q in cases:
        for pol in (1, -1):
            yield phase, seed, q, pol


def batch(folder, pool, phase):
    jobs = []
    for arm in arms(phase):
        _, seed, q, pol = arm
        i, t, h = originals()[seed]
        idx = list(np.flatnonzero(h[0])).index(q)
        ray = aligned(i, t, q)[int(pol < 0)] if phase == "axis" else None
        jobs.append((folder, arm, idx, ray))
    yield from pool.map(execute, jobs)


def paths(phase):
    return HERE / (phase + ".json.gz"), HERE / (phase + ".npz")


def generate(repo, phase):
    book, path = paths(phase)
    meta = pins(phase)
    rows = {}
    parts = {}
    with packet.collider(repo) as folder, ProcessPoolExecutor(max_workers=3) as pool:
        for key, row, tape in batch(folder, pool, phase):
            rows[key] = row
            for label, array in tape.items():
                parts.setdefault(label, []).append(array)
            if len(rows) % 256 == 0:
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
        if row["law"] != law.LAW or info["level"] != 0:
            raise ValueError("wrong law or level")
        stop = start + info["passes"]
        tape = {k: v[start:stop] for k, v in data.items()}
        h = tape.pop("hand")
        runs.verify(row, tape, h)
        yield arm, row["probe"], (info, tape, h)
        start = stop
    if any(len(v) != start for v in data.values()):
        raise ValueError("surplus rows")


if __name__ == "__main__":
    generate(Path(sys.argv[1]), sys.argv[2])
