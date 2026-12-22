"""Fresh, ordinary complete Thread histories. Keep only one home's measurements."""

from pathlib import Path
import sys
import numpy as np
from . import settle as s, feedback, one_home

VIEW = s.HERE / "fresh_view"
BOOK = {f"L3-{i}": i for i in range(1713001, 1713004)}


def pin():
    return dict(
        **s.pin(),
        selection=s.digest(s.HERE / "FRESH_PLAN.md"),
        reader=s.digest(s.HERE / "LOCAL_PLAN.md"),
    )


def one(job):
    kernel, root, key, seed = job
    sample = s.law.settle(3, seed, kernel)
    s.check_replay(sample, s.law.simulate(3, seed, late=True))
    seals = s.run.check_copies(*sample)
    initial = sample[0]["initial_loads"]
    h = int(np.argmax(np.array(initial) != 1))
    head, tape, _, seal = s.law.deliver(*sample, h)
    if (
        "seed" in head
        or seal["active_sha256"] != seals[0]["active_sha256"]
        or initial != head["initial_loads"]
    ):
        raise ValueError("origin")
    edges, corners, peers, _ = one_home.chart(h)
    sign = np.where(h < peers, 1, -1)
    n = head["passes"]
    file = root / (key + ".npz")
    np.savez_compressed(
        file,
        word=s.reader.sphere._codes(head).reshape(1280, n, 3)[h],
        lab=tape["lab"][:, h],
        lo=tape["lo"][:, edges] * sign,
        hi=tape["hi"][:, edges] * sign,
        rate=tape["rate"][:, corners],
    )
    print(key, h, n, flush=True)
    return key, dict(
        home=h,
        initial_prefix=initial[: h + 1],
        writes=n,
        strict=head["strict_repairs"],
        seals=[*seals, seal],
        full=feedback.full_digest(sample),
        file=s.digest(file),
    )


if __name__ == "__main__":
    s.repeat.generate(Path(sys.argv[1]), Path(sys.argv[2]), BOOK, pin(), task=one)
