"""Change seven fresh orderings at a previously witnessed Thread comparison."""

from contextlib import contextmanager
from pathlib import Path
import sys
from types import SimpleNamespace
from unittest.mock import patch

import numpy as np

from ..local_signal import feedback, packet, settle as s
from ..passage import settle as prior

HERE = Path(__file__).parent
VIEW = HERE / "eight_view"
BOOK = {f"{i:03}": i for i in range(128)}
SEED = 1552002
KEY = f"L2-{SEED}"
EDGES = np.array([342, 337, 204, 339, 208, 33, 206])


def pin():
    return dict(
        plan=s.digest(HERE / "PLAN.md"),
        prior=s.digest(prior.ROOT / "manifest.json"),
        source=s.digest(prior.ROOT / (KEY + ".npz")),
        collider=s.run.booking.KERNEL,
        kernel=s.run.KERNEL_HASH,
        numpy=np.__version__,
    )


@contextmanager
def swap(mask, *, fresh=False):
    repeat = np.random.default_rng([SEED, 180, mask]) if fresh else None

    class Draws(np.random.Generator):
        count = 0

        def normal(self, *, size):
            if fresh and self.count >= 5:
                if size == (2, 480):
                    self.count += 1
                return repeat.normal(size=size)
            z = super().normal(size=size)
            if size == (2, 480):
                self.count += 1
                if self.count == 5:
                    if fresh:
                        z[:, EDGES] = repeat.normal(size=(2, 7))
                        return z
                    change = EDGES[(mask >> np.arange(7)) % 2 == 1]
                    z[:, change] = z[::-1, change].copy()
            elif size not in (480, (162, 4)):
                raise ValueError("unexpected noise")
            return z

    streams = []

    def opening(seed):
        if streams or seed != SEED:
            raise ValueError("stream")
        feedback.shuttle.np = np
        streams.append(Draws(np.random.default_rng(seed).bit_generator))
        return streams[0]

    proxy = SimpleNamespace(random=SimpleNamespace(default_rng=opening))
    with patch.object(feedback.shuttle, "np", proxy):
        yield
    if len(streams) != 1 or streams[0].count < 6:
        raise ValueError("missing comparison")


def one(job, *, fresh=False):
    kernel, root, key, mask = job
    with swap(mask, fresh=fresh):
        sample = s.law.settle(2, SEED, kernel)
    with swap(mask, fresh=fresh):
        s.check_replay(sample, s.law.simulate(2, SEED, late=True))
    seals = s.run.check_copies(*sample)
    for h in (294, 295):
        info, tape, sign, stamp = s.law.deliver(*sample, h)
        if (
            stamp["receiver"] != h
            or stamp["active_sha256"] != seals[0]["active_sha256"]
            or "seed" in info
        ):
            raise ValueError("wrong receipt")
        seals.append(stamp)
    n = info["passes"]
    if mask == 0 and not fresh:
        original = prior.cases(prior.ROOT)[KEY]
        if original["seals"] != seals[:2] or original["writes"] != n:
            raise ValueError("different original")
        other, observed, hands = prior.read(KEY)
        if other != prior.window.through(info, tape, n)[0]:
            raise ValueError("different history")
        np.testing.assert_array_equal(hands, sign)
        for k, z in observed.items():
            np.testing.assert_array_equal(tape[k], z)
    word = s.reader.sphere._codes(info).reshape(320, n, 3).transpose(1, 0, 2)
    path = root / (key + ".npz")
    if fresh:
        np.savez_compressed(
            path,
            word=word.astype("u1"),
            lab=tape["lab"].astype("<u2"),
            hand=sign.astype("i1"),
            winner=np.packbits(tape["lo"] > tape["hi"], axis=1),
            lo=tape["lo"][4, EDGES],
            hi=tape["hi"][4, EDGES],
            close=tape["close"][4],
        )
    else:
        np.savez_compressed(
            path,
            word=word.astype("u1"),
            lab=tape["lab"].astype("<u2"),
            hand=sign.astype("i1"),
            winner=np.packbits(tape["lo"] > tape["hi"], axis=1),
            **{k: tape[k][:6] for k in ("lo", "hi", "close", "rate")},
        )
    if mask % 8 == 0:
        print(key, n, flush=True)
    return key, dict(
        setting=mask,
        writes=n,
        strict=sample[0]["strict_repairs"],
        seals=seals,
        file=s.digest(path),
        full=feedback.full_digest(sample),
    )


if __name__ == "__main__":
    root = Path(sys.argv[2])
    s.repeat.generate(Path(sys.argv[1]), root, BOOK, pin(), task=one)
    packet.pack(root, Path(sys.argv[3]), BOOK)
