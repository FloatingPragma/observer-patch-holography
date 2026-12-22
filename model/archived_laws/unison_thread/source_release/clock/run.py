"""Conditional L1 preparation, complete Thread consent and an independent legal replay."""

from contextlib import contextmanager
from itertools import product
import json
from pathlib import Path
import sys
from types import SimpleNamespace
from unittest.mock import patch

import numpy as np

from .. import run as release
from ...local_signal import feedback, settle as s

HERE = Path(__file__).parent
VIEW = HERE / "view"
PLAN = "09b51a03c414c75ee684ceb15c824559c340760989cc6ed2afec30143dcc7119"
SEEDS = range(1731001, 1731017)
SETTINGS = list(product(SEEDS, (-1, 1), (-1, 0, 1)))
BOOK = {f"{i:03}": v for i, v in enumerate(SETTINGS)}
HOMES = (0, 4, 12, 13, 15, 79)


def pin():
    if s.digest(HERE / "PLAN.md") != PLAN:
        raise ValueError("different calibration")
    return dict(
        plan=PLAN,
        collider=s.run.booking.KERNEL,
        kernel=s.run.KERNEL_HASH,
        numpy=np.__version__,
    )


@contextmanager
def prepare(seed, q, source):
    """Condition only the initialization, ballot and specified instrument draws."""
    _, mesh, edges, _, _ = release.chart()
    hold = {}
    for home in (12, 13):
        ids = np.flatnonzero((mesh.pair == home).any(1))
        peers = mesh.pair[ids].sum(1) - home
        centers = (
            {15: 2, 8: 1, 16: -1}
            if home == 12
            else {int(h): 3 if h == 15 else -1 for h in peers}
        )
        polarity = q if home == 12 else -q
        hold[home] = (
            ids,
            polarity * np.where(peers > home, 1, -1),
            np.array([centers[h] for h in peers]),
        )
    assert not set(hold[12][0]) & set(hold[13][0])

    class Probe(np.random.Generator):
        write = 0
        stage = 0

        def integers(self, *args, **kwargs):
            z = super().integers(*args, **kwargs)
            if self.stage or args != (7,) or kwargs != {"size": 80}:
                raise ValueError("unexpected opening")
            self.stage = 1
            loads = np.ones(80, int)
            loads[[0, 4, 12, 13]] += [-source, source, q, -q]
            return np.array([0, 1, 6], dtype=z.dtype)[loads]

        def permutation(self, n):
            if self.stage != 1 or n != 80:
                raise ValueError("ballot")
            self.stage = 2
            return np.argsort(
                np.lexsort((super().permutation(n), np.isin(np.arange(n), [0, 4])))
            )

        def normal(self, *, size):
            z = super().normal(size=size)
            if size == (2, 120):
                self.write += 1
                if self.write == 1:
                    mean = z.mean(0)
                    theta = release.truncate((z[0] - z[1]) / np.sqrt(2), -1e-6, 1e-6)
                    z = np.array([mean + theta / np.sqrt(2), mean - theta / np.sqrt(2)])
                if self.write <= 2:
                    for ids, direction, _ in hold.values():
                        flip = ids[(z[0, ids] > z[1, ids]) != (direction > 0)]
                        z[:, flip] = z[::-1, flip].copy()
                elif self.write == 3:
                    e = edges[13, 15]
                    if (z[0, e] > z[1, e]) != (q > 0):
                        z[:, e] = z[::-1, e].copy()
            elif size == 120:
                if self.write == 2:
                    for ids, direction, centers in hold.values():
                        z[ids] = direction * release.truncate(
                            z[ids],
                            (centers - 0.01) / np.sqrt(3),
                            (centers + 0.01) / np.sqrt(3),
                        )
            elif size != (42, 4):
                raise ValueError("unexpected detector")
            return z

    streams = []

    def opening(key):
        if key != seed or streams:
            raise ValueError("unexpected stream")
        release.shuttle.np = np
        streams.append(Probe(np.random.default_rng(seed).bit_generator))
        return streams[0]

    with patch.object(
        release.shuttle,
        "np",
        SimpleNamespace(random=SimpleNamespace(default_rng=opening)),
    ):
        yield
    if len(streams) != 1 or streams[0].stage != 2 or streams[0].write != 3:
        raise ValueError("unexpected active length")


def deliveries(sample):
    """Verify active records, every seal and the common contents."""
    log, tape, book = sample
    s.law.audit(log, tape, book)
    seals = []
    receipt = None
    for h in HOMES:
        header, meters, sign, seal = s.law.deliver(*sample, h)
        if seal["receiver"] != h or "seed" in header:
            raise ValueError("receiver")
        if receipt is None:
            receipt = header, meters, sign
        else:
            if (
                header != receipt[0]
                or seal["active_sha256"] != seals[0]["active_sha256"]
            ):
                raise ValueError("disagreement")
            np.testing.assert_array_equal(sign, receipt[2])
            for k in meters:
                np.testing.assert_array_equal(meters[k], receipt[1][k])
        if h == 12:
            home = (header, meters, sign)
        seals.append(seal)
    return home, seals


def one(job):
    kernel, base, key, setting = job
    with prepare(*setting):
        sample = s.law.settle(1, setting[0], kernel)
    with prepare(*setting):
        s.check_replay(sample, s.law.simulate(1, setting[0], late=True))
    _, seals = deliveries(sample)
    log, tape, book = sample
    path = base / (key + ".npz")
    np.savez_compressed(
        path,
        log=np.frombuffer(
            json.dumps(log, sort_keys=True, separators=(",", ":")).encode(), "u1"
        ),
        **tape,
        **{f"book_{k}": v for k, v in book.items()},
    )
    return key, dict(
        setting=setting,
        seals=seals,
        file=s.digest(path),
        full=feedback.full_digest(sample),
    )


def load(root=VIEW):
    meta = json.loads((root / "manifest.json").read_bytes())
    if list(meta["cases"]) != list(BOOK) or any(
        meta[k] != v for k, v in pin().items() if k != "numpy"
    ):
        raise ValueError("wrong registry")
    for key, setting in BOOK.items():
        item = meta["cases"][key]
        path = root / (key + ".npz")
        if list(setting) != item["setting"] or s.digest(path) != item["file"]:
            raise ValueError("archive changed")
        with np.load(path, allow_pickle=False) as a:
            m = dict(a)
        log = json.loads(m.pop("log").tobytes())
        book = {k[5:]: m.pop(k) for k in list(m) if k.startswith("book_")}
        sample = log, m, book
        if log["seed"] != setting[0] or feedback.full_digest(sample) != item["full"]:
            raise ValueError("history changed")
        records, seals = deliveries(sample)
        if seals != item["seals"]:
            raise ValueError("receipt changed")
        yield setting, records


if __name__ == "__main__":
    s.repeat.generate(Path(sys.argv[1]), Path(sys.argv[2]), BOOK, pin(), task=one)
