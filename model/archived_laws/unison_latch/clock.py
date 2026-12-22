"""New single-hand measurement after the charged crossing at 3–4."""

from math import sqrt, pi, sin, asin
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import json
import sys
import gzip
import numpy as np
from ..chime import ports
from ..unison_knot import runs
from ..unison_reply import packet
from . import acquire as A, forecast as F, law

HERE = A.HERE
name = A.name
SEED = A.SEED
STEPS = 22
LOSS = (2 - sqrt(3)) / 93
CAL = LOSS * pi / 6
SCALE = ports.N[1, 0] * sqrt(1 - ports.N[1, 0] ** 2) / 2
SETTINGS = (0, -1, 1)


def predicted(j, loss):
    return 0.25 + SCALE * sin(j * CAL + loss * pi / 6)


def rays():
    _, _, (info, t, _) = next(A.load("fit"))
    rep, inc, m = F.response(info, t)
    axis = ports.N[1]
    perp = np.array([1, 0, 0]) - axis[0] * axis
    a, b = np.column_stack((axis, perp / np.linalg.norm(perp))).T
    pair = np.vstack((np.column_stack((a, b)), np.zeros((2, 2), complex)))
    pair[:, 1] *= np.exp(-1j * pi / 6)
    for edge, angle in ((3, -rep["turn"]), (3, -inc[3]), (2, -inc[2]), (27, inc[27])):
        pair = ports.pulse(int(m.port[edge]), angle) @ pair
    return [
        (pair[:, 0] + 1j * np.exp(-1j * j * CAL) * pair[:, 1]) / sqrt(2)
        for j in SETTINGS
    ]


def freeze():
    data = dict(
        loss=LOSS,
        predictions=[[float(predicted(j, d)) for j in SETTINGS] for d in (0, LOSS)],
    )
    print(data)
    path = HERE / "clock_forecast.json"
    if path.exists() and json.loads(path.read_bytes()) != data:
        raise ValueError("forecast changed")
    path.write_text(json.dumps(data, indent=2) + "\n")


class Detector:
    def __init__(self, probe):
        self.rng = np.random.default_rng([SEED, 638])
        self.probe = probe

    def random(self, n):
        u = self.rng.random(n)
        if self.probe is not None:
            if n != 3:
                raise ValueError("unexpected detector slots")
            u[1] = self.probe
            self.probe = None
        return u


def execute(arm, folder, ray, probe):
    key = name(arm)
    probes = probe

    def source(seed):
        if seed == [SEED, 638]:
            return Detector(probe)
        if seed != SEED:
            raise ValueError("stream")
        return np.random.default_rng(seed)

    def instrument(write, site):
        if (write, site) == (1, 3):
            return ray

    actual = law.settle(0, SEED, folder, source=source, instrument=instrument)
    replay = law.simulate(0, SEED, source=source, instrument=instrument, late=True)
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

    if arm[0] != "random" and (
        len(hand) != 1 or list(np.flatnonzero(hand[0])) != [0, 3, 4]
    ):
        raise ValueError(("read location", key))
    meta = dict(
        probe=probes,
        law=actual[0]["law"],
        info=info,
        full=full,
        seals=seals,
        terminal=terminal.tolist(),
    )
    return key, meta, dict(hand=hand, **tape)


def arms():
    for j in SETTINGS:
        for k in range(STEPS):
            yield j, k


def scan(job):
    folder, j, ray = job
    b = [0.0, 1.0]
    data = []
    for k in range(STEPS):
        mid = sum(b) / 2
        row = execute((j, k), folder, ray, mid)
        data.append(row)
        b[int(row[2]["hand"][0, 3] < 0)] = mid
    return data


def batch(folder, pool, phase):
    if phase != "clock":
        raise ValueError("phase")
    for rows in pool.map(
        scan, [(folder, j, r) for j, r in zip(SETTINGS, rays(), strict=True)]
    ):
        yield from rows


def pins(phase):
    return dict(
        phase=phase,
        prior=A.pins("test"),
        files={
            k: packet.digest(HERE / k)
            for k in (
                "clock.py",
                "CLOCK_PLAN.md",
                "clock_forecast.json",
                "duration.json",
            )
        },
    )


def score():
    bands = {j: [0.0, 1.0] for j in SETTINGS}
    _, _, (info, t, h) = next(A.load("fit"))
    settings = dict(zip(SETTINGS, rays(), strict=True))
    for (j, k), probe, (i, u, g) in load():
        if i != info or not np.array_equal(g[0, 0], h[0, 0]):
            raise ValueError("opening changed")
        for key in t:
            expected = t[key].copy()
            if key == "view":
                expected[0, 3] = settings[j]
            np.testing.assert_allclose(u[key], expected, atol=1e-10, rtol=0)
        b = bands[j]
        if probe != sum(b) / 2:
            raise ValueError("bisection")
        b[int(g[0, 3] < 0)] = probe
    bound = 1.0
    for j, (lo, hi) in bands.items():
        bound = min(bound, 6 / pi * (asin((hi + 1e-9 - 0.25) / SCALE) - j * CAL))
    checks = [
        [
            bool(lo - 1e-9 <= predicted(j, d) <= hi + 1e-9)
            for j, (lo, hi) in bands.items()
        ]
        for d in (0, LOSS)
    ]
    return dict(
        receipt=packet.digest(paths("clock")[0]),
        brackets=list(bands.values()),
        hits=checks,
        max_loss=bound,
        max_chord=sqrt(1 - (1 - bound) ** 2),
    )


def paths(phase):
    return HERE / (phase + ".json.gz"), HERE / (phase + ".npz")


def generate(repo, phase="clock"):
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


def load(phase="clock"):
    book, path = paths(phase)
    header = json.loads(gzip.decompress(book.read_bytes()))
    rows = header.pop("cases")
    specs = list(arms())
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
    if sys.argv[1] == "freeze":
        freeze()
    elif sys.argv[1] == "score":
        data = score()
        (HERE / "clock_read.json").write_text(
            json.dumps(data, indent=2, allow_nan=False) + "\n"
        )
        print(data)
    else:
        generate(Path(sys.argv[1]))
