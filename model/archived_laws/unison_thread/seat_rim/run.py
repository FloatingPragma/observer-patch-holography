"""Compare a vacancy and a double on three contrasts of the same opening."""

from contextlib import contextmanager
from itertools import product, permutations
from math import asin, sin, cos, erf, sqrt
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch
import sys

import numpy as np
from scipy.optimize import brentq
from scipy.special import ndtri

from ..seat_stock import eight_run as old

HERE = Path(__file__).parent
VIEW = HERE / "view"
EDGES = np.array([*old.EDGES, 244, 4, 246, 283, 140, 276])
PERM = np.array(list(permutations(range(3))))
SITES = (295, 292, 293, 212, 294, 213, 300, 221, 0, 3, 64, 2, 258, 259, 270, 257)
SEED = old.SEED
s = old.s
# m indexes the reference width. g is 0 for reference and 1 for the same volume.
BOOK = {
    f"{i:03}": setting
    for i, setting in enumerate(
        product(((0, 0), (0, 1), (1, 0), (1, 1), (2, 0)), range(3), (-1, 1), range(32))
    )
}
BOOK = {k: (*m, axis, polarity, j) for k, (m, axis, polarity, j) in BOOK.items()}


def angle(k):
    return asin(erf(k / sqrt(2)))


def stock(q, k):
    chi = angle(k)
    return q**1.5 * (chi - sin(chi) * cos(chi))


def setting(m, g):
    if m == 2:
        return 0.5, 0.0
    k = (0.4, 0.6)[m]
    if g == 2:
        return 0.95, k
    if not g:
        return 0.75, k
    # These are the instrument inputs in view/manifest.json. Root finders
    # can choose neighbouring floats. Check the volume equation afresh,
    # then use the actual opening width for both generation and replay.
    width = (0.3541652410164218, 0.5288697397138437)[m]
    v = stock(0.75, k)
    root = brentq(lambda h: stock(0.95, h) - v, 0, k, xtol=1e-15)
    if not abs(root - width) <= 2e-15:
        raise ArithmeticError("inconsistent equal-volume preparation")
    return 0.95, width


def pin():
    return dict(
        **old.pin(),
        rim=s.digest(HERE / "PLAN.md"),
        convention=s.digest(HERE / "CONVENTION.md"),
        settings=[setting(m, g) for m, g in ((0, 0), (0, 1), (1, 0), (1, 1), (2, 0))],
    )


def direct(pairs, config):
    """Within each contrast band only the order of the two offers is set."""
    m, g, axis, positive, _ = config
    q, k = setting(m, g)

    def prefer(index, low, width):
        a, b = pairs[:, index]
        if abs(a - b) < sqrt(2) * width and (a > b) != low:
            pairs[:, index] = b, a

    prefer(0, True, ndtri(q))
    side = positive == 1
    if axis == 0:
        prefer(2, side, k)
        prefer(7, side, k)
    else:
        other = side if axis == 1 else not side
        prefer(4, not side, k)
        prefer(6, not other, k)
        prefer(8, side, k)
        prefer(9, not other, k)


@contextmanager
def prepare(index, config, fixed=None, *, condition=None, stream_id=181):
    stream = np.random.default_rng(
        [SEED, stream_id, index] if condition is None else [SEED, 182, index // 3]
    )
    streams = []
    replay = []

    class Opening(np.random.Generator):
        count = 0

        def normal(self, *, size):
            if size == (2, 480):
                self.count += 1
            elif size not in ((162, 4), 480):
                raise ValueError("draws")
            if self.count < 5:
                return super().normal(size=size)
            if self.count == 5 and size == (2, 480):
                raw = super().normal(size=size)
                chosen = stream.normal(size=(2, len(EDGES)))
                if fixed is None:
                    if condition is None:
                        direct(chosen, config)
                    else:
                        condition(chosen, config, 5)
                    replay.append(chosen.copy())
                else:
                    chosen = fixed
                raw[:, EDGES] = chosen
                return raw
            z = stream.normal(size=size)
            if condition is not None and self.count == 6 and size == (2, 480):
                condition(z, config, 6)
            return z

    def start(seed):
        if streams or seed != SEED:
            raise ValueError("seed")
        old.feedback.shuttle.np = np
        streams.append(Opening(np.random.default_rng(seed).bit_generator))
        return streams[0]

    proxy = SimpleNamespace(random=SimpleNamespace(default_rng=start))
    with patch.object(old.feedback.shuttle, "np", proxy):
        yield replay
    if len(streams) != 1 or streams[0].count < 6:
        raise ValueError("comparison absent")


def one(job, *, condition=None, stream_id=181):
    kernel, root, key, config = job
    with prepare(
        int(key), config, condition=condition, stream_id=stream_id
    ) as prepared:
        sample = s.law.settle(2, SEED, kernel)
    with prepare(
        int(key), config, prepared[0], condition=condition, stream_id=stream_id
    ):
        s.check_replay(sample, s.law.simulate(2, SEED, late=True))
    seals = s.run.check_copies(*sample)
    for h in (294, 258, 295, 0) if stream_id == 183 else (294, 258, 0):
        head, tape, sign, seal = s.law.deliver(*sample, h)
        if (
            "seed" in head
            or seal["receiver"] != h
            or seal["active_sha256"] != seals[0]["active_sha256"]
        ):
            raise ValueError("unmatched reports")
        if h:
            seals.append(seal)
        elif seal != seals[0]:
            raise ValueError("different anchor")
    n = head["passes"]
    words = s.reader.sphere._codes(head).reshape(320, n, 3).transpose(1, 0, 2)
    ranks = np.argsort(tape["lab"], axis=2)
    code = np.full((n, 320), -1, dtype="i1")
    for a, p in enumerate(PERM):
        code[(ranks == p).all(2)] = a
    if code.min() < 0:
        raise ValueError("order")
    path = root / (key + ".npz")
    # Directions retained through settlement. Numeric readings only at the test.
    np.savez_compressed(
        path,
        word=words.astype("u1"),
        slots=code,
        hand=sign.astype("i1"),
        winner=np.packbits(tape["lo"] > tape["hi"], axis=1),
        lo=tape["lo"][4:6, EDGES],
        hi=tape["hi"][4:6, EDGES],
        close=tape["close"][4],
        neighbors=np.sort(tape["lab"][0], axis=1).astype("<u2"),
    )
    if int(key) % 32 == 0:
        print(key, config, n, flush=True)
    return key, dict(
        setting=config,
        writes=n,
        strict=sample[0]["strict_repairs"],
        seals=seals,
        file=s.digest(path),
        full=old.feedback.full_digest(sample),
    )


if __name__ == "__main__":
    folder = Path(sys.argv[2])
    s.repeat.generate(Path(sys.argv[1]), folder, BOOK, pin(), task=one)
    old.packet.pack(folder, Path(sys.argv[3]), BOOK)
