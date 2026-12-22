"""Change input draws only. Every observation comes from the complete Reply law."""

from concurrent.futures import ProcessPoolExecutor
from itertools import product
import json
from pathlib import Path
import sys
from types import SimpleNamespace
from unittest.mock import patch

import numpy as np

from .. import law, packet, records
from ..crossing.run import digest

HERE = Path(__file__).parent
BOOK = HERE / "manifest.json"
DATA = HERE / "delivered.npz"
SEED = 2021507
HOMES = [0, 19, 1, 2, 9, 18]
INSIDE = [0, 1, 2, 3, 4, 5, 6, 15]
RANK = [8, 10, 2, 4, 5, 6, 19, 16, 9, 7, 15, 1, 3, 0, 14, 11, 18, 17, 12, 13]
CUT = [(2, 9), (3, 8), (4, 7), (5, 19), (6, 16), (15, 10)]
WAITS = [2, 3, 8]
TERMINAL = [1, 2, 9, 18]


def settings():
    for panel in ("quiet", "background"):
        for k in WAITS if panel == "quiet" else [2]:
            for s, b, j in product(
                (-1, 0, 1), range(2 if panel == "quiet" else 1), range(4)
            ):
                yield (panel, k, s, b, j)


def start_load(s):
    loads = np.ones(20, dtype=int)
    for a, b in CUT:
        loads[a] = 1 - s
        loads[b] = 1 + s
    loads[1] = 0
    loads[18] = 2
    return loads


def prepare(raw, edges, t, setting):
    panel, k, s, analyser, phase = setting
    if t > k + 1:
        return raw
    low, high = edges.T
    mean = raw.mean(axis=0)
    sign = np.sign(raw[0] - raw[1])
    if t <= k:
        sign[low == 1] = -1
        sign[high == 1] = 1
    else:
        for edge, (a, b) in enumerate(edges):
            if (a, b) in ((1, 2), (2, 9)):
                sign[edge] = 1
            elif (a, b) == (9, 18):
                continue
            elif a in (1, 2, 9):
                sign[edge] = -1
            elif b in (1, 2, 9):
                sign[edge] = 1
    sign[low == 18] = 1
    sign[(high == 18) & (low != 9)] = -1
    if t <= k:
        sign[(high == 18) & (low == 9)] = -1
    # The physical contrast is (lo-hi)/sqrt(12). Raw errors are scaled by sqrt(6).
    if panel == "background" and t <= k:
        changed = np.sign(raw[0] - raw[1]) != sign
        raw[:, changed] = raw[::-1, changed].copy()
        return raw
    angle = np.full(30, 2 * np.pi)
    if t == k + 1 and analyser:
        angle[(low == 9) & (high == 18)] = np.pi
    delta = sign * angle / np.sqrt(2)
    return np.stack([mean + delta, mean - delta])


class Inputs:
    def __init__(self, setting, u, shot):
        self.random = SimpleNamespace(default_rng=self.start)
        self.setting = setting
        self.u = u
        self.shot = shot
        self.masks = []
        self.opens = []
        mesh = law.sphere.sphere(0).tolist()
        sides = {}
        for home, corners in enumerate(mesh):
            for j, v in enumerate(corners):
                sides.setdefault(tuple(sorted((corners[j - 1], v))), []).append(home)
        self.edges = np.array([sides[k] for k in sorted(sides)])

    def __getattr__(self, key):
        return getattr(np, key)

    def start(self, seed):
        setting = self.setting
        panel, k, s, b, j = setting
        owner = self
        if seed == SEED:
            rng = np.random.default_rng(seed)
            self.opens.append([])
            log = self.opens[-1]

            class Opening:
                def integers(self, n, *, size):
                    if (n, size) != (7, 20):
                        raise ValueError("opening shape")
                    rng.integers(n, size=size)
                    return np.array([0, 1, 6])[start_load(s)]

                def permutation(self, n):
                    if n != 20:
                        raise ValueError("ballots")
                    rng.permutation(n)
                    return 19 - np.argsort(RANK)

                def normal(self, *, size):
                    raw = rng.normal(size=size)
                    if size == (2, 30):
                        log.append(len(log) + 1)
                        return prepare(raw, owner.edges, log[-1], setting)
                    if size not in (30, (12, 4)):
                        raise ValueError("unexpected input")
                    return raw

            return Opening()
        if seed != [SEED, 638]:
            raise ValueError("stream")
        if owner.shot is None:
            rng = np.random.default_rng(seed)
        else:
            arm = (s + 1) * 8 + 4 * b + j
            rng = np.random.default_rng([SEED, 20261220, arm, owner.shot])
        self.masks.append([])
        mask = self.masks[-1]

        class Detector:
            def random(self, size):
                v = rng.random(size)
                mask.append(size)
                if len(mask) == k + 1 and owner.u is not None and size == len(TERMINAL):
                    v[2] = owner.u
                return v

        return Detector()


def execute(base, setting, u=None, shot=None):
    inp = Inputs(setting, u, shot)
    with patch.object(law, "np", inp):
        meta, arr = packet.settle(
            base, SEED, phase=(1, setting[-1] * np.pi / 2), extra=HOMES[2:]
        )
    if (
        len(inp.masks) != 2
        or inp.masks[0] != inp.masks[1]
        or inp.opens != [list(range(1, meta["writes"] + 1))] * 2
    ):
        raise ValueError("driver disagreement")
    return meta, arr


def eligible(setting, hand):
    k = setting[1]
    return (
        len(hand) == k + 1
        and np.flatnonzero(hand[k]).tolist() == TERMINAL
        and not np.any(hand[:k, 1])
    )


def panel(job):
    base, setting = job
    left, right = 0.0, 1.0
    data = []
    for _ in range(8):
        u = (left + right) / 2
        meta, arr = execute(base, setting, u=u)
        data.append((u, None, meta, arr))
        if not eligible(setting, arr["hand"]):
            break
        if arr["hand"][-1, 9] == 1:
            left = u
        else:
            right = u
    if setting[1] == 8:
        for j in range(4):
            meta, arr = execute(base, setting, shot=j)
            data.append((None, j, meta, arr))
    return data


def pins():
    return dict(
        **packet.pin(),
        driver=packet.digest(Path(__file__)),
        service=packet.digest(packet.HERE / "packet.py"),
        plan=packet.digest(HERE / "PLAN.md"),
        seed=SEED,
        receivers=HOMES,
    )


def generate(repo):
    rows, arrays, panels = {}, {}, []
    with packet.collider(repo) as base, ProcessPoolExecutor(max_workers=4) as pool:
        for setting, observations in zip(
            settings(),
            pool.map(panel, [(base, row) for row in settings()]),
            strict=True,
        ):
            trials = []
            for u, j, m, arr in observations:
                key = digest(arr)
                if key in rows and m != rows[key]:
                    key += "-" + m["full"]
                if key in rows and m != rows[key]:
                    raise ValueError("different seals")
                rows[key] = m
                arrays.update({key + "_" + k: v for k, v in arr.items()})
                trials.append([u, j, key])
            panels.append(dict(setting=list(setting), trials=trials))
            if len(panels) % 12 == 0:
                print(
                    len(panels),
                    "settings",
                    sum(len(r["trials"]) for r in panels),
                    "settlements",
                    flush=True,
                )
    packet.save(BOOK, DATA, dict(**pins(), cases=rows, panels=panels), arrays)


def load():
    meta = json.loads(BOOK.read_text())
    rows = meta.pop("cases")
    panels = meta.pop("panels")
    if meta != dict(**pins(), file=packet.digest(DATA)) or set(rows) != {
        x[2] for p in panels for x in p["trials"]
    }:
        raise ValueError("wrong archive")
    with np.load(DATA, allow_pickle=False) as f:
        cache = {}
        for setting, p in zip(settings(), panels, strict=True):
            if list(setting) != p["setting"]:
                raise ValueError("changed settings")
            trials = []
            for u, j, key in p["trials"]:
                if key not in cache:
                    row = rows[key]
                    i, t, h = packet.unpack(f, key)
                    arr = dict(info=f[key + "_info"], **t, hand=h)
                    if (
                        digest(arr) != key.split("-")[0]
                        or row["law"] != law.LAW
                        or len(h) != row["writes"]
                        or [r["receiver"] for r in row["seals"]] != HOMES
                        or len({r["active_sha256"] for r in row["seals"]}) != 1
                    ):
                        raise ValueError("changed deliveries")
                    records.verify(i, t, h)
                    cache[key] = (i, t, h)
                trials.append((u, j, cache[key]))
            yield setting, trials


if __name__ == "__main__":
    generate(Path(sys.argv[1]))
