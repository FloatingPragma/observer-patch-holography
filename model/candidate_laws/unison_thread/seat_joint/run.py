"""Full implementations of the three registered L2 contact experiments."""

from contextlib import contextmanager
from itertools import product
from math import sqrt
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch
import sys

import numpy as np
from scipy.special import ndtr, ndtri

from ..seat_rim import run as earlier

old = earlier.old
s = old.s
HERE = Path(__file__).parent
VIEW = HERE / "view"
BOOK = {
    f"{i:03}": t
    for i, t in enumerate(
        [("mask", i) for i in range(8)]
        + [("fresh", i) for i in range(192)]
        + [
            ("cell", i, *c)
            for i, c in enumerate(
                product(range(2), range(2), (-1, 1), *([range(2)] * 5))
            )
        ]
    )
}
RECEIVERS = [0, 319, 105, 107, 242]
EDGES = np.array([314, 168, 308, 310])
SEED = old.SEED


def pin():
    return dict(
        **earlier.pin(),
        joint=s.digest(HERE / "PLAN.md"),
        admission=s.digest(HERE / "ADMISSION.md"),
    )


def bounds(cell):
    _, _, size, g, h, gate, first, x, y, c = cell
    q, k = earlier.setting(size, g)

    def cut(bit, p):
        return (1 - p, 1.0) if bit else (0.0, 1 - p)

    # 105 is lower than 242. 107 is higher than 104.
    return [
        (0.0, q) if gate else (q, 1.0),
        cut(x, ndtr(h * k)),
        cut(y, ndtr(-h * (2 * g - 1) * gate * k)),
        cut(c, 0.5),
    ]


def restrict(raw, cell):
    """Directly sample each interval of raw differences giving a chosen winner."""
    z = (raw[0] - raw[1]) / sqrt(2)
    means = raw.mean(axis=0)
    lower, upper = np.array(bounds(cell)).T
    u = lower + (upper - lower) * ndtr(z)
    if not np.all((lower < u) & (u < upper)):
        raise ArithmeticError("boundary")
    tail = ndtri(u)
    tail[0] = (2 * cell[6] - 1) * ndtri((1 + u[0]) / 2)
    if not np.isfinite(tail).all():
        raise ArithmeticError("infinite draw")
    # Apply the actual offer preference to the raw restricted draws.
    _, k = earlier.setting(cell[2], cell[3])
    sign = cell[4]
    for i, want in ((1, sign), (2, -sign * (2 * cell[3] - 1) * cell[5])):
        if want and abs(tail[i]) < k:
            tail[i] = want * abs(tail[i])
    return np.stack([means + tail / sqrt(2), means - tail / sqrt(2)])


@contextmanager
def opening(setting, *, phase=None):
    arm, i = setting[:2]
    stream = np.random.default_rng([SEED, 185 if arm == "fresh" else 186, i])
    streams = []

    class Draws(np.random.Generator):
        count = 0

        def normal(self, *, size):
            new = size == (2, 480)
            if new:
                self.count += 1
            elif size not in (480, (162, 4)):
                raise ValueError("unexpected draw")
            if arm == "fresh" and self.count >= 3:
                return stream.normal(size=size)
            raw = super().normal(size=size)
            if new and self.count == 3:
                if arm == "mask":
                    cols = EDGES[1:][(i >> np.arange(3)) % 2 == 1]
                    raw[:, cols] = raw[::-1, cols].copy()
                    if phase is not None:
                        mean = raw[:, 310].mean()
                        half = phase / sqrt(2)
                        raw[:, 310] = mean + half, mean - half
                elif arm == "cell":
                    raw[:, EDGES] = restrict(stream.normal(size=(2, 4)), setting)
                else:
                    raise ValueError("arm")
            return raw

    def start(seed):
        if streams or seed != SEED:
            raise ValueError("seed")
        old.feedback.shuttle.np = np
        streams.append(Draws(np.random.default_rng(seed).bit_generator))
        return streams[0]

    with patch.object(
        old.feedback.shuttle,
        "np",
        SimpleNamespace(random=SimpleNamespace(default_rng=start)),
    ):
        yield
    if len(streams) != 1 or streams[0].count < 4:
        raise ValueError("incomplete")


def one(job):
    kernel, root, key, setting = job
    with opening(setting):
        sample = s.law.settle(2, SEED, kernel)
    with opening(setting):
        s.check_replay(sample, s.law.simulate(2, SEED, late=True))
    seals = s.run.check_copies(*sample)
    for h in RECEIVERS[2:]:
        info, tape, sign, seal = s.law.deliver(*sample, h)
        if (
            "seed" in info
            or seal["receiver"] != h
            or seal["active_sha256"] != seals[0]["active_sha256"]
        ):
            raise ValueError("different receivers")
        seals.append(seal)
    n = info["passes"]
    if setting == ("mask", 0):
        base = old.prior.cases(old.prior.ROOT)[old.KEY]
        other, observed, hands = old.prior.read(old.KEY)
        if (
            base["seals"] != seals[:2]
            or n != base["writes"]
            or other != old.prior.window.through(info, tape, n)[0]
        ):
            raise ValueError("different original")
        np.testing.assert_array_equal(hands, sign)
        for col, val in observed.items():
            np.testing.assert_array_equal(tape[col], val)
    words = s.reader.sphere._codes(info).reshape(320, n, 3).transpose(1, 0, 2)
    rank = np.argsort(tape["lab"], axis=2)
    code = np.full((n, 320), -1, dtype="i1")
    for j, p in enumerate(earlier.PERM):
        code[(rank == p).all(2)] = j
    if code.min() < 0:
        raise ValueError("order")
    path = root / (key + ".npz")
    np.savez_compressed(
        path,
        word=words.astype("u1"),
        slots=code,
        hand=sign.astype("i1"),
        winner=np.packbits(tape["lo"] > tape["hi"], axis=1),
        lo=tape["lo"][2:4],
        hi=tape["hi"][2:4],
        close=tape["close"][2],
        neighbors=np.sort(tape["lab"][0], axis=1).astype("<u2"),
    )
    if int(key) % 32 == 0:
        print(key, setting, n, flush=True)
    return key, dict(
        setting=setting,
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
