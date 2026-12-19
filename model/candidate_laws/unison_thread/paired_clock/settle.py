"""Condition the initial preparation and within-pair orders only. Run complete Thread."""

from contextlib import contextmanager
from functools import lru_cache
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch
import json
import sys
import numpy as np

from ...chime import sphere, memory
from ...unison import versions
from ...unison_shuttle import law as shuttle
from .. import law, run
from ..caps import repeat
from ..payment.run import check_replay

HERE = Path(__file__).parent
digest = run.booking.digest
BOOK = {
    f"L{level}-{arm}": (level, 1610001 + 1000 * level, arm)
    for level in (2, 3)
    for arm in ("pp", "pm")
}
END = 67
CYCLES = tuple((L, w) for L in (1, 2) for w in (1, 3, 5, 8))


def rounds(i):
    d = 2
    for k in range(8):
        lag, wait = CYCLES[(k + i) % 8]
        r = d + lag
        s = r + wait
        u = s + lag
        yield d, r, s, u
        d = u + 1
    if d != END + 1:
        raise ArithmeticError("different end")


@lru_cache(None)
def layout(level):
    faces = sphere.sphere(level)
    neighbors = sphere.adjacency(faces)
    n = len(faces)
    sides, _, slot, _ = memory.chart(
        dict(level=level, faces=faces.tolist(), neighbors=neighbors)
    )
    pairs = np.empty((len(sides), 2), int)
    for h, peers in enumerate(neighbors):
        for k, j in enumerate(peers):
            pairs[slot[h, k]] = sorted((h, j))
    old = sphere.sphere(0)
    inside = np.repeat(
        np.stack([np.any(old == c, axis=1) for c in (0, 3)]).astype(int),
        4**level,
        axis=1,
    )
    a, b = pairs.T
    cuts = inside[:, a] - inside[:, b]
    sides = pairs[cuts.any(axis=0)]
    marked = set(sides.ravel())
    if len(marked) != 2 * len(sides) or len(sides) != 10 * 2**level:
        raise ValueError("nonmatching cuts")
    rank = np.zeros(n, int)
    rank[list(marked)] = 2 - inside[:, list(marked)].sum(axis=0)
    available = set(range(n))

    def remove(homes):
        for h in homes:
            available.difference_update([h, *neighbors[h]])

    remove(marked)
    vacancy = max(available)
    remove([vacancy])
    paths = []

    def take(a, m, b):
        if (
            not {a, m, b} <= available
            or {a, b} - set(neighbors[m])
            or a in neighbors[b]
        ):
            raise ValueError("additional contact")
        paths.append((a, m, b))
        remove(paths[-1])

    take(0, 3, 2)
    for h in range(n):
        free = sorted(available.intersection(neighbors[h]))
        if h in available and len(free) >= 2:
            take(free[0], h, free[1])
    return pairs, rank, cuts, vacancy, paths


def settings(level, arm):
    pairs, rank, cuts, vacancy, paths = layout(level)
    f = {
        "pp": cuts[0] + cuts[1],
        "pm": cuts[0] - cuts[1],
        "blank": np.zeros_like(cuts[0]),
    }[arm]
    marks = f != 0
    initial = np.ones(len(rank), int)
    initial[pairs[marks, 0]] -= f[marks]
    initial[pairs[marks, 1]] += f[marks]
    initial[vacancy] = 0
    orders = np.zeros((END, len(pairs)), np.int8)
    a, b = pairs.T

    def keep(h, start, stop, polarity=1):
        orders[start - 1 : stop, a == h] = polarity
        orders[start - 1 : stop, b == h] = -polarity

    keep(vacancy, 1, END, -1)
    for i, (h, m, v) in enumerate(paths):
        initial[h] = 2
        keep(h, 1, 1)
        for d, r, s, u in rounds(i):
            for t, j, k in ((d, h, m), (r, m, v), (s, v, m), (u, m, h)):
                # The winning endpoint keeps the excess both after it moves
                # and at any remaining contacts on this write. Before the
                # move, the donor wins every contact except the chosen one.
                keep(j, t, t)
                keep(k, t, t)
            keep(m, d + 1, r - 1)
            keep(v, r + 1, s - 1)
            keep(m, s + 1, u - 1)
    return initial, rank, orders


@contextmanager
def intervention(level, seed, arm, renew=None):
    initial, rank, orders = settings(level, arm)
    n = len(initial)
    used = []
    renewed = []

    class Opening(np.random.Generator):
        stage = 0
        count = 0

        def integers(self, *args, **kwargs):
            if self.stage or args != (7,) or kwargs != {"size": n}:
                raise ValueError("unexpected labels")
            x = super().integers(*args, **kwargs)
            self.stage = 1
            return np.array([0, 1, 6], dtype=x.dtype)[initial]

        def permutation(self, m):
            if m != n or self.stage != 1:
                raise ValueError("unexpected ballot")
            self.stage = 2
            return np.argsort(np.lexsort((super().permutation(m), rank)))

        def normal(self, *, size):
            x = super().normal(size=size)
            if size == (2, orders.shape[1]):
                if self.count < len(orders):
                    v = orders[self.count]
                    swap = (v != 0) & ((x[0] > x[1]) != (v > 0))
                    x[:, swap] = x[::-1, swap].copy()
                self.count += 1
            elif renew is not None and self.count == 70 and size == orders.shape[1]:
                if renewed or level != 2 or arm != "pp" or seed != 1612001:
                    raise ValueError("unexpected meter request")
                pair = layout(level)[0]
                (e,) = np.flatnonzero((pair == [164, 244]).all(1))
                x[e] = np.random.default_rng([seed, 70, 164, 244, renew]).normal()
                renewed.append(int(e))
            elif size not in ((n // 2 + 2, 4), orders.shape[1]):
                raise ValueError("unexpected stream")
            return x

    def begin(s):
        if s != seed or used:
            raise ValueError("wrong start")
        shuttle.np = np
        g = Opening(np.random.default_rng(seed).bit_generator)
        used.append(g)
        return g

    with patch.object(
        shuttle, "np", SimpleNamespace(random=SimpleNamespace(default_rng=begin))
    ):
        yield
        if (
            not used
            or used[0].count <= END
            or (renew is not None and len(renewed) != 1)
        ):
            raise ValueError("early stop")


def execute(level, seed, arm, kernel=None, *, renew=None):
    with versions.active_reads(law.trigger), intervention(level, seed, arm, renew):
        if kernel is None:
            sample = shuttle.simulate(level, seed, 0, late=True)
        else:
            sample = shuttle.settle(level, seed, kernel)
        return law._tag(*sample)


def one(job, *, renew=None):
    kernel, root, key, setting = job
    sample = execute(*setting, kernel=kernel, renew=renew)
    check_replay(sample, execute(*setting, renew=renew))
    log, tape, book = sample
    seals = run.check_copies(*sample)
    for h in (3, 2):
        _, _, _, seal = law.deliver(*sample, h)
        if seal["receiver"] != h or seal["active_sha256"] != seals[0]["active_sha256"]:
            raise ValueError("different reports")
        seals.append(seal)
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
        kernel=run.KERNEL_HASH,
        collider=run.booking.KERNEL,
    )


if __name__ == "__main__":
    repeat.generate(Path(sys.argv[1]), Path(sys.argv[2]), BOOK, pin(), task=one)
