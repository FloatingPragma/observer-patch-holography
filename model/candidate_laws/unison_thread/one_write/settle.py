"""Catalogue every legal offer arm with unchanged Thread and paired legal replays."""

from contextlib import contextmanager
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch
from functools import lru_cache
import sys
import json

import numpy as np
from ...chime import sphere, memory
from ...unison import versions
from ...unison.round_screen import geometry
from ...unison_shuttle import law as shuttle
from .. import law, run
from ..caps import repeat
from ..payment.run import check_replay

HERE = Path(__file__).parent
BOOK = {
    f"L{level}-{a}{b}": (level, 1620001 + level * 1000, a, b)
    for level in (1, 2, 3)
    for a in (0, 1)
    for b in (0, 1)
}
digest = run.booking.digest


@lru_cache(None)
def design(level):
    faces = sphere.sphere(level)
    peers = sphere.adjacency(faces)
    mesh = geometry.chart(faces)
    p, _ = geometry._labels(faces, mesh.edges, 2**level)
    hit = (p[faces, 0] > 0).sum(1)
    belt = set(np.flatnonzero((hit > 0) & (hit < 3)).tolist())
    if not len(belt) % 2 or any(len(belt.intersection(peers[h])) != 2 for h in belt):
        raise ValueError("ring assumption")

    def strip(sites):
        return set(sites).union(*(peers[i] for i in sites))

    for a in sorted(belt):
        r = [a, min(belt.intersection(peers[a]))]
        while r[-1] != a:
            (nxt,) = belt.intersection(peers[r[-1]]) - {r[-2]}
            r.append(nxt)
            if len(r) > len(belt) + 1:
                raise ValueError("invalid belt")
        r.pop()
        if len(r) != len(belt):
            raise ValueError("multiple rings")
        b = r[len(r) // 2]
        (v,) = set(peers[a]) - belt
        (x,) = set(peers[b]) - belt
        if x == v:
            continue
        for u in sorted(set(peers[v]) - belt - {x}):
            available = set(range(len(faces))) - strip(belt | {u, v, x})
            for h in sorted(available):
                free = sorted(available.intersection(peers[h]))
                if len(free) >= 2:
                    return r, v, u, free[0], h, free[1]
    raise ValueError("no separated control")


def setup(level, launch, forward):
    r, v, u, d, h, z = design(level)
    faces = sphere.sphere(level)
    graph = sphere.adjacency(faces)
    n = len(faces)
    _, _, slots, _ = memory.chart(
        dict(level=level, faces=faces.tolist(), neighbors=graph)
    )
    a, b = r[0], r[len(r) // 2]
    initial = np.ones(n, int)
    initial[[a, u, d]] = 2
    initial[[v, z]] = 0
    priority = r[1::2] + r[::2]
    ranks = np.zeros(n, int)
    ranks[priority] = np.arange(len(r), 0, -1)
    order = np.zeros((3, 3 * n // 2), np.int8)

    def favour(t, i, j, winner):
        ix = slots[i, graph[i].index(j)]
        order[t - 1, ix] = 1 if winner == min(i, j) else -1

    def hold(t, i, double):
        for j in graph[i]:
            favour(t, i, j, i if double else j)

    hold(1, v, False)
    hold(1, u, True)
    hold(1, b, True)
    for i, j in zip(r, r[1:] + [a], strict=True):
        favour(1, i, j, i if (i == a and not launch) or (i == b and not forward) else j)
    for t in (1, 2, 3):
        hold(t, d, True)
        hold(t, z, False)
        if t > 1:
            hold(t, h, False)
            favour(t, h, z, z)
    return initial, ranks, order


@contextmanager
def intervention(seed, initial, ranks, order):
    n = len(initial)
    streams = []

    class Offered(np.random.Generator):
        state = 0
        offerings = 0

        def integers(self, *args, **kwargs):
            if self.state or args != (7,) or kwargs != {"size": n}:
                raise ValueError("unexpected labels")
            raw = super().integers(*args, **kwargs)
            self.state = 1
            return np.array([0, 1, 6], dtype=raw.dtype)[initial]

        def permutation(self, size):
            if size != n or self.state != 1:
                raise ValueError("unexpected ordering")
            self.state = 2
            return np.argsort(np.lexsort((super().permutation(n), ranks)))

        def normal(self, *, size):
            x = super().normal(size=size)
            if size == (2, order.shape[1]):
                if self.offerings < len(order):
                    mode = order[self.offerings]
                    flip = (mode != 0) & ((x[0] > x[1]) != (mode > 0))
                    x[:, flip] = x[::-1, flip].copy()
                self.offerings += 1
            elif size not in (order.shape[1], (n // 2 + 2, 4)):
                raise ValueError("wrong meter")
            return x

    def opening(i):
        if i != seed or streams:
            raise ValueError("second stream")
        shuttle.np = np
        streams.append(Offered(np.random.default_rng(seed).bit_generator))
        return streams[0]

    with patch.object(
        shuttle, "np", SimpleNamespace(random=SimpleNamespace(default_rng=opening))
    ):
        yield
        if not streams or streams[0].offerings not in (2, 3):
            raise ValueError("wrong length")


def execute(level, seed, a, b, kernel=None):
    with versions.active_reads(law.trigger), intervention(seed, *setup(level, a, b)):
        sample = (
            shuttle.simulate(level, seed, 0, late=True)
            if kernel is None
            else shuttle.settle(level, seed, kernel)
        )
    return law._tag(*sample)


def copies(sample, level):
    seals = run.check_copies(*sample)
    r = design(level)[0]
    for h in dict.fromkeys([r[0], r[len(r) // 2]]):
        info, _, _, seal = law.deliver(*sample, h)
        if (
            seal["receiver"] != h
            or "seed" in info
            or seal["active_sha256"] != seals[0]["active_sha256"]
        ):
            raise ValueError("different histories")
        seals.append(seal)
    return seals


def one(job):
    kernel, root, key, setting = job
    sample = execute(*setting, kernel=kernel)
    check_replay(sample, execute(*setting))
    log, tape, book = sample
    seals = copies(sample, setting[0])
    dest = root / key
    dest.mkdir()
    (dest / "home.json").write_text(
        json.dumps(log, sort_keys=True, separators=(",", ":")) + "\n"
    )
    np.savez_compressed(dest / "pass.npz", **tape)
    np.savez_compressed(dest / "versions.npz", **book)
    print(key, log["passes"], flush=True)
    return key, dict(
        writes=log["passes"],
        strict=log["strict_repairs"],
        seals=seals,
        files={f: digest(dest / f) for f in run.booking.FILES},
    )


def pin():
    return dict(
        plan=digest(HERE / "PLAN.md"),
        collider=run.booking.KERNEL,
        kernel=run.KERNEL_HASH,
    )


if __name__ == "__main__":
    repeat.generate(Path(sys.argv[1]), Path(sys.argv[2]), BOOK, pin(), task=one)
