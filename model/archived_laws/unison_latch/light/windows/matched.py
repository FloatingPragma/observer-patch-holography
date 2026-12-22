"""Control-preserving coupling of the law's fresh hand draws."""

from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import gzip
import json
import sys

import numpy as np

from ....unison_reply import packet
from ... import law
from ..refinement import acquire as A, later
from . import acquire as W

HERE = W.HERE
name = A.name
paths = W.paths


class Hand:
    def __init__(self, arm, reference):
        self.offers = later.Exchange(arm)
        self.seed = arm[0]
        self.uniforms = np.random.default_rng([self.seed, 638])
        self.reference = reference
        self.write = 0
        self.sites = []
        self.trace = []

    def instrument(self, write, site):
        if self.write + 1 != write or write != self.offers.writes:
            raise ValueError("instrument time")
        self.sites.append(site)
        # Latch uses the ordinary sharp analyser when this hook returns None.
        return None

    def random(self, size):
        if self.write == self.offers.writes:
            # No active offers. Only the default delivery/seal read remains.
            if self.sites:
                raise ValueError("unsampled sites")
            return self.uniforms.random(size)
        if self.write + 1 != self.offers.writes or len(self.sites) != size:
            raise ValueError("call order")
        sites = np.array(self.sites, int)
        if not (np.diff(sites) > 0).all():
            raise ValueError("hand order")
        draws = np.random.default_rng([self.seed, 638, 1, self.write + 1]).random(80)
        if self.write < len(self.reference):
            base = self.reference[self.write]
            draws[base] = self.uniforms.random(int(base.sum()))
        self.trace.append(sites)
        self.write += 1
        self.sites = []
        return draws[sites]

    def source(self, seed):
        if seed == self.seed:
            return self.offers
        if seed == [self.seed, 638]:
            return self
        raise ValueError("unexpected input stream")


def arms(phase):
    if phase != "addressed":
        raise ValueError(phase)
    for p in W.PHASES:
        yield from W.arms(p)


def pins(phase):
    return dict(
        phase=phase,
        parents={p: packet.digest(W.paths(p)[0]) for p in W.PHASES},
        protocol=packet.digest(HERE / "MATCH_PLAN.md"),
        driver=packet.digest(Path(__file__)),
    )


def batch(folder, pool, phase):
    masks = {arm[0]: h != 0 for arm, (_, _, h) in W.load("opening") if arm[2] < 0}
    jobs = [(folder, arm, masks[arm[0]]) for arm in arms(phase)]
    yield from pool.map(execute, jobs)


def execute(job):
    folder, arm, mask = job
    key = name(arm)
    n = 80
    opening = arm[0]
    f = Hand(arm, mask)
    g = Hand(arm, mask)
    actual = law.settle(1, opening, folder, source=f.source, instrument=f.instrument)
    replay = law.simulate(
        1, opening, source=g.source, instrument=g.instrument, late=True
    )
    full = packet.full_digest(actual)
    if full != packet.full_digest(replay) or actual[0] != replay[0]:
        raise ValueError(("schedule", key))
    law.audit(*actual)
    info, tape, hand, seal = law.deliver(*actual, 0)
    for sites, signs in zip(f.trace, hand, strict=True):
        np.testing.assert_array_equal(sites, np.flatnonzero(signs))
    if arm[2] < 0:
        old = json.loads(gzip.decompress(W.paths("opening")[0].read_bytes()))
        if full != old["cases"][key]["full"]:
            raise ValueError("ordinary control changed")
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


def generate(repo, phase="addressed"):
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


def load(phase="addressed"):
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
        yield arm, (info, tape, h)
        start = stop
    if any(len(v) != start for v in data.values()):
        raise ValueError("surplus rows")


if __name__ == "__main__":
    generate(Path(sys.argv[1]))
