"""Three prescribed writes, then unrestricted Thread until the last seal."""

from contextlib import contextmanager
from functools import lru_cache
from itertools import permutations, product
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch
import sys

import numpy as np
from scipy.special import ndtr, ndtri

from ...unison_shuttle import law as shuttle
from ..local_signal import feedback, settle as s

HERE = Path(__file__).parent
VIEW = HERE / "view"
PLAN = "5446feef0b5d77e861248be0a3143d33677c285c268efce1983a257f7870a3b0"
TOWARD = (8, 16, 15)
P = 12
OTHER = 79
MEASURES = (0, 4, P, OTHER)
PANEL = {"fine": 0.03, "wide": 0.6}
SIGNS = (-1, 1)
LEVELS = (-1, 0, 1)
PERMS = tuple(permutations(range(3)))
SEED = 1721001


def settings():
    for label, orders in (("fine", range(6)), ("wide", range(6)), ("ambient", [0])):
        for i, charge, source, bits in product(orders, SIGNS, LEVELS, range(8)):
            yield SEED, label, i, charge, source, bits
    for seed, charge, source in product(range(1722001, 1722033), SIGNS, LEVELS):
        yield seed, "release", 0, charge, source, None


BOOK = {f"{i:04}": v for i, v in enumerate(settings())}


def pin():
    if s.digest(HERE / "PLAN.md") != PLAN:
        raise ValueError("changed experiment")
    return dict(
        plan=PLAN,
        collider=s.run.booking.KERNEL,
        kernel=s.run.KERNEL_HASH,
        numpy=np.__version__,
    )


@lru_cache(None)
def chart():
    faces = s.reader.sphere.sphere(1).tolist()
    neighbors = s.reader.sphere.adjacency(faces)
    mesh = s.reader.layout(
        dict(faces=faces, level=1, partners=[sorted(row) for row in neighbors])
    )
    edges = {tuple(row): i for i, row in enumerate(mesh.pair)}
    ids = np.array([edges[min(P, j), max(P, j)] for j in TOWARD])
    orient = np.where(P < np.array(TOWARD), 1, -1)
    return faces, mesh, edges, ids, orient


def initial(q, source):
    a = np.ones(80, dtype=int)
    a[[0, 4, P, OTHER]] += [-source, source, q, -q]
    return a


def truncate(z, lower, upper):
    """Probability transform on the prescribed interval, in standard deviations."""
    a, b = ndtr(lower), ndtr(upper)
    return ndtri(a + (b - a) * ndtr(z))


@contextmanager
def prepare(setting):
    seed, group, perm, q, source, bits = setting
    _, mesh, _, ids, orient = chart()
    away = np.flatnonzero(np.any(mesh.pair == OTHER, axis=1))
    if set(away) & set(ids) or len(away) != 3:
        raise ValueError("bad probe")

    class Source(np.random.Generator):
        stage = 0
        write = 0

        def integers(self, *args, **kwargs):
            raw = super().integers(*args, **kwargs)
            if self.stage or args != (7,) or kwargs != {"size": 80}:
                raise ValueError("unexpected load draw")
            self.stage = 1
            return np.array([0, 1, 6], dtype=raw.dtype)[initial(q, source)]

        def permutation(self, n):
            if self.stage != 1 or n != 80:
                raise ValueError("unexpected ballot")
            self.stage = 2
            return np.argsort(
                np.lexsort((super().permutation(n), np.isin(np.arange(n), [0, 4])))
            )

        def normal(self, *, size):
            z = super().normal(size=size)
            if size == (2, 120):
                self.write += 1
                if self.write == 1 and group != "release":
                    mean = z.mean(0)
                    angle = truncate((z[0] - z[1]) / np.sqrt(2), -1e-6, 1e-6)
                    z = np.array([mean + angle / np.sqrt(2), mean - angle / np.sqrt(2)])

                def order(edges, low):
                    flip = edges[(z[0, edges] > z[1, edges]) != low]
                    z[:, flip] = z[::-1, flip].copy()

                if self.write <= 2:
                    order(ids, (q * orient) > 0)
                if self.write <= 3:
                    order(away, (mesh.pair[away, 0] == OTHER) == (-q > 0))
                if self.write == 3 and bits is not None:
                    order(ids, (bits >> np.arange(3)) % 2 == 1)
            elif size == 120:
                if self.write == 2 and group in PANEL:
                    centers = PANEL[group] * np.arange(-1, 2)
                    draws = truncate(
                        z[ids],
                        (centers - 0.002) / np.sqrt(3),
                        (centers + 0.002) / np.sqrt(3),
                    )
                    z[ids] = orient * draws[list(PERMS[perm])]
            elif size != (42, 4):
                raise ValueError("unknown instrument")
            return z

    streams = []

    def opening(key):
        if key != seed or streams:
            raise ValueError("wrong initialization")
        shuttle.np = np
        streams.append(Source(np.random.default_rng(seed).bit_generator))
        return streams[0]

    with patch.object(
        shuttle, "np", SimpleNamespace(random=SimpleNamespace(default_rng=opening))
    ):
        yield
    if len(streams) != 1 or streams[0].stage != 2 or streams[0].write < 3:
        raise ValueError("release unreached")


def one(job):
    kernel, dest, key, setting = job
    with prepare(setting):
        sample = s.law.settle(1, setting[0], kernel)
    with prepare(setting):
        s.check_replay(sample, s.law.simulate(1, setting[0], late=True))
    ends = s.run.check_copies(*sample)
    seals = []
    for h in MEASURES:
        head, tape, sign, seal = s.law.deliver(*sample, h)
        if (
            seal["receiver"] != h
            or seal["active_sha256"] != ends[0]["active_sha256"]
            or "seed" in head
        ):
            raise ValueError("wrong delivery")
        seals.append(seal)
        if h == P:
            n = head["passes"]
            # Every column here is in the packet delivered at 12.
            data = dict(
                initial=np.asarray(head["initial_loads"], "u1"),
                ballot=np.asarray(head["ballots"], "u1"),
                word=s.reader.sphere._codes(head)
                .reshape(80, n, 3)
                .transpose(1, 0, 2)[:3],
                lab=tape["lab"][:3].astype("u1"),
                hand=sign[:3],
                lo=tape["lo"][:3],
                hi=tape["hi"][:3],
                rate=tape["rate"][:2],
                close=tape["close"][:2],
            )
    path = dest / (key + ".npz")
    np.savez_compressed(path, **data)
    if int(key) % 40 == 0:
        print(key, setting, n, flush=True)
    return key, dict(
        writes=n,
        strict=head["strict_repairs"],
        setting=setting,
        seals=seals,
        full=feedback.full_digest(sample),
        file=s.digest(path),
    )


if __name__ == "__main__":
    s.repeat.generate(Path(sys.argv[1]), Path(sys.argv[2]), BOOK, pin(), task=one)
