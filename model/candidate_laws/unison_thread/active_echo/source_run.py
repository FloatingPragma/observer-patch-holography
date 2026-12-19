"""Prepare a separate ring transfer, then run one prompt guarded round trip."""

from dataclasses import dataclass
from itertools import product
from pathlib import Path
import sys

import numpy as np

from ..local_signal.packet import pack
from ..source_release.run import truncate
from . import guard, run as r

VIEW = r.HERE / "source_view"
BANDS = {"low": 0.47, "high": 0.53, "ambient": None}
BOOK = {
    f"{i:04}": setting
    for i, setting in enumerate(
        product(range(1791001, 1791033), BANDS, (-1, 1), (-1, 0, 1))
    )
}


def pin():
    return dict(**guard.pin(), source=r.s.digest(r.HERE / "SOURCE_PLAN.md"))


@dataclass(frozen=True)
class Preparation:
    band: str
    q: int
    source: int

    def loads(self, values):
        values[[8, 12]] = np.array([0, 1, 6])[[1 - self.source, 1 + self.source]]

    def ballot(self, raw):
        return np.argsort(np.lexsort((raw, np.isin(np.arange(len(raw)), [8, 12]))))

    def condition(self, z, size, completed_openings, ids):
        center = BANDS[self.band]
        if center is None:
            return
        if size == (2, 120) and completed_openings == 0:
            mean = z.mean(0)
            axis = truncate((z[0] - z[1]) / np.sqrt(2), -1e-6, 1e-6) / np.sqrt(2)
            z[0], z[1] = mean + axis, mean - axis
        if size == 120 and completed_openings == 2:
            e = ids[0, 16]
            z[e] = self.q * truncate(
                z[e], (center - 0.002) / np.sqrt(3), (center + 0.002) / np.sqrt(3)
            )


def one(job):
    kernel, root, key, setting = job
    seed, band, q, source = setting
    p = Preparation(band, q, source)
    config = seed, q, "guard"
    with r.laboratory(config, preparation=p) as masks:
        sample = r.s.law.settle(1, seed, kernel)
    with r.laboratory(config, masks, preparation=p):
        r.s.check_replay(sample, r.s.law.simulate(1, seed, late=True))
    seals = r.s.run.check_copies(*sample)
    copies = [r.s.law.deliver(*sample, h) for h in (6, 8, 12)]
    seals.extend(a[3] for a in copies)
    if len({x["active_sha256"] for x in seals}) != 1:
        raise ValueError("different receipts")
    info, tape, sign, _ = r.s.law.deliver(*sample, 0)
    n = info["passes"]
    if n <= len(masks) or "seed" in info:
        raise ValueError("tail or packet")
    word = r.s.reader.sphere._codes(info).reshape(80, n, 3).transpose(1, 0, 2)
    ends = r.chart()[-1]
    path = root / f"{key}.npz"
    np.savez_compressed(
        path,
        ballot=np.asarray(info["ballots"], dtype="u1"),
        lab=tape["lab"].astype("u1"),
        word=word.astype("u1"),
        hand=sign.astype("i1"),
        lo=tape["lo"][:, ends],
        hi=tape["hi"][:, ends],
        winner=np.packbits(tape["lo"] > tape["hi"], axis=-1),
        mask=np.packbits(np.stack(masks), axis=-1),
        rate=tape["rate"][:2],
        close=tape["close"][:2],
        first=np.stack([tape[k][0] for k in ("lo", "hi")]),
    )
    if int(key) % 32 == 0:
        print(key, setting, n, flush=True)
    return key, dict(
        setting=setting,
        writes=n,
        controlled=len(masks),
        strict=sample[0]["strict_repairs"],
        seals=seals,
        file=r.s.digest(path),
        full=r.feedback.full_digest(sample),
    )


if __name__ == "__main__":
    folder = Path(sys.argv[2])
    r.s.repeat.generate(Path(sys.argv[1]), folder, BOOK, pin(), task=one)
    pack(folder, Path(sys.argv[3]), BOOK)
