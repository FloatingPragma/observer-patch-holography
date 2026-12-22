"""Run a local transponder on the active journals and replay every offer."""

from contextlib import contextmanager
from functools import lru_cache
from pathlib import Path
import sys
from types import SimpleNamespace
from unittest.mock import patch

import numpy as np

from ..local_signal import feedback, settle as s

HERE = Path(__file__).parent
VIEW = HERE / "view"
A, B, R = 0, 6, 79
PEERS = ((16, 3, 4), (9, 20, 7))
ROUTES = (
    (0, 16, 12, 15, 13, 10, 11, 9, 6),
    (0, 3, 2, 24, 62, 21, 23, 20, 6),
    (6, 7, 4, 0),
)
BOOK = {
    str(1771001 + i): (
        1771001 + i,
        (-1) ** i,
        ("ordinary", "prompt", "forward")[i // 2],
    )
    for i in range(6)
}
COUNT = 48


def pin():
    return dict(
        plan=s.digest(HERE / "PLAN.md"),
        collider=s.run.booking.KERNEL,
        kernel=s.run.KERNEL_HASH,
        numpy=np.__version__,
    )


def limits(setting):
    if setting[-1] == "guard":
        return (10, 4416)
    return (10, 1536) if setting[-1] == "forward" else (96, 8192)


@lru_cache(None)
def chart():
    faces = s.reader.sphere.sphere(1).tolist()
    adjacent = s.reader.sphere.adjacency(faces)
    mesh = s.reader.layout(
        dict(level=1, faces=faces, partners=[sorted(x) for x in adjacent])
    )
    low, high = mesh.pair.T
    ids = np.full((80, 80), -1)
    ids[low, high] = ids[high, low] = np.arange(120)
    nodes = set(sum(ROUTES, ()))
    along = {(min(i, j), max(i, j)) for row in ROUTES for i, j in zip(row, row[1:])}
    internal = {(a, b) for a, b in mesh.pair if a in nodes and b in nodes}
    if (
        along != internal
        or nodes.intersection([R, *adjacent[R]])
        or set(faces[A]).intersection(faces[B])
        or len(nodes) != sum(len(p) - 2 for p in ROUTES) + 2
    ):
        raise ValueError("paths")
    wall = {int(ids[i, j]): i for i in nodes for j in adjacent[i] if j not in nodes}
    forward = {
        int(ids[i, j]): j
        for row in ROUTES
        for i, j in zip(row[1:-2], row[2:-1], strict=True)
    }
    ends = np.stack(
        [ids[h, list(peers)] for h, peers in zip((A, B), PEERS, strict=True)]
    )
    return mesh, ids, wall, forward, ends


class Endpoint:
    """Each controller receives only its own previous committed reports."""

    def __init__(self, index, mode, wait):
        self.index = index
        self.peers = PEERS[index]
        self.mode = mode
        self.wait = wait
        self.time = 0
        self.done = 0
        self.due = None

    def sending(self):
        return (
            self.due[1]
            if self.due
            and 0 <= self.time + 1 - self.due[0] <= int(self.mode == "guard")
            else None
        )

    def commit(self, lab, words, lo, hi):
        self.time += 1
        t = self.time
        x, y = abs(lo[:2] - hi[:2])
        if x == y:
            raise ValueError("magnitude tie")
        bit = int(x < y)
        incoming = np.flatnonzero((words // 27 == 1) & (words // 3 % 3 != 1))
        if not len(incoming):
            if self.index == 0 and t == 2:
                self.due = (t + 1, self.peers[bit])
            return
        if len(incoming) != 1:
            raise ValueError("multiple arrivals")
        peer = int(lab[incoming[0]])
        if self.index == 0:
            if peer == 4:
                self.done += 1
                self.due = (t + 1 + int(self.mode == "guard"), self.peers[bit])
            else:
                self.due = (t + 1, peer)
        else:
            delay = 0
            if peer != 7 and self.mode != "prompt" and self.peers[bit] != peer:
                delay = self.wait
            self.due = (t + 1 + int(self.mode == "guard") + delay, 7)


@contextmanager
def laboratory(setting, frozen=None, *, preparation=None):
    seed, q, mode = setting
    wait, cap = limits(setting)
    mesh, ids, wall, forward, ends = chart()
    low, high = mesh.pair.T
    stations = [Endpoint(i, mode, wait) for i in range(2)]
    base = np.full(120, -1)
    for i, h in wall.items():
        base[i] = h
    count = 192 if mode == "guard" else COUNT
    if preparation is not None:
        if mode != "guard":
            raise ValueError("a source needs guarded gates")
        stations = [Endpoint(i, mode, 0) for i in range(2)]
        count, cap = 1, 14
    if mode in ("forward", "guard"):
        for i, h in forward.items():
            base[i] = h
    for h, edges in zip((A, B), ends, strict=True):
        base[edges] = h
    base[(low == R) | (high == R)] = R
    original = feedback.versions.Versions.repair
    used = []
    flips = []

    def commit(writer, codes, lo, hi, rate, close, flag, lab=None):
        result = original(writer, codes, lo, hi, rate, close, flag, lab)
        if stations[0].done < count and stations[0].time < cap:
            for h, actor, e in zip((A, B), stations, ends, strict=True):
                actor.commit(lab[h], codes[h], lo[e], hi[e])
        return result

    class Opening(np.random.Generator):
        loaded = False
        tick = 0

        def integers(self, *args, **kwargs):
            values = super().integers(*args, **kwargs)
            if self.loaded or args != (7,) or kwargs != {"size": 80}:
                raise ValueError("unexpected opening")
            self.loaded = True
            values.fill(1)
            if preparation is not None:
                preparation.loads(values)
            values[A], values[R] = (6, 0) if q == 1 else (0, 6)
            return values

        def permutation(self, n):
            raw = super().permutation(n)
            return raw if preparation is None else preparation.ballot(raw)

        def normal(self, *, size):
            z = super().normal(size=size)
            if preparation is not None:
                preparation.condition(z, size, self.tick, ids)
            if size != (2, 120):
                return z
            self.tick += 1
            if frozen is not None:
                if self.tick > len(frozen):
                    return z
                mask = frozen[self.tick - 1]
            else:
                if self.tick > cap or stations[0].done >= count:
                    return z
                if stations[0].time != self.tick - 1:
                    raise ValueError("previous write")
                target = base.copy()
                for h, actor in zip((A, B), stations, strict=True):
                    j = actor.sending()
                    if j is not None and not (h == A and self.tick == cap):
                        target[ids[h, j]] = j
                keep_low = (target == low) == (q > 0)
                keep_low[(low == R) | (high == R)] ^= True
                mask = (target >= 0) & ((z[0] > z[1]) != keep_low)
                flips.append(mask)
            z[:, mask] = z[::-1, mask].copy()
            return z

    def start(key):
        if used or key != seed:
            raise ValueError("stream")
        feedback.shuttle.np = np
        used.append(Opening(np.random.default_rng(seed).bit_generator))
        return used[0]

    with (
        patch.object(
            feedback.shuttle,
            "np",
            SimpleNamespace(random=SimpleNamespace(default_rng=start)),
        ),
        patch.object(
            feedback.versions.Versions,
            "repair",
            original if frozen is not None else commit,
        ),
    ):
        yield flips
    if len(used) != 1 or not used[0].loaded:
        raise ValueError("missing opening")


def one(job):
    kernel, root, key, setting = job
    seed, q, mode = setting
    with laboratory(setting) as masks:
        sample = s.law.settle(1, seed, kernel)
    with laboratory(setting, masks):
        s.check_replay(sample, s.law.simulate(1, seed, late=True))
    seals = s.run.check_copies(*sample)
    info, tape, sign, b = s.law.deliver(*sample, B)
    if b["active_sha256"] != seals[0]["active_sha256"] or b["receiver"] != B:
        raise ValueError("delivery")
    n = info["passes"]
    if n <= len(masks):
        raise ValueError("no uncontested tail")
    slots = s.reader.sphere._codes(info).reshape(80, n, 3).transpose(1, 0, 2)
    ends = chart()[-1]
    file = root / (key + ".npz")
    np.savez_compressed(
        file,
        lab=tape["lab"].astype("u1"),
        word=slots.astype("u1"),
        hand=sign.astype("i1"),
        lo=tape["lo"][:, ends],
        hi=tape["hi"][:, ends],
        winner=np.packbits(tape["lo"] > tape["hi"], axis=-1),
        mask=np.packbits(np.stack(masks), axis=-1),
    )
    print(key, mode, len(masks), n, flush=True)
    return key, dict(
        setting=setting,
        writes=n,
        controlled=len(masks),
        strict=sample[0]["strict_repairs"],
        seals=[*seals, b],
        file=s.digest(file),
        full=feedback.full_digest(sample),
    )


if __name__ == "__main__":
    s.repeat.generate(Path(sys.argv[1]), Path(sys.argv[2]), BOOK, pin(), task=one)
