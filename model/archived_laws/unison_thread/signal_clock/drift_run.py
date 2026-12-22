"""Calibrate B and D simultaneously on full L3 settlements."""

from pathlib import Path
import sys
import numpy as np
from . import station_run as run
from .run import HERE, s

BOOK = {
    str(1763001 + i): (1763001 + i, 2 * ((i // 2) % 2) - 1, 2 * (i % 2) - 1)
    for i in range(80)
}
SITES = ((1038, 191), (1215, 192))
VIEW = HERE / "drift_view"


def pin():
    return dict(
        plan=s.digest(HERE / "DRIFT_PLAN.md"),
        station=s.digest(HERE / "STATION_PLAN.md"),
        collider=s.run.booking.KERNEL,
        kernel=s.run.KERNEL_HASH,
        numpy=np.__version__,
    )


def one(job):
    kernel, root, key, setting = job
    seed, *signs = setting
    probes = [(h, q, t) for (h, t), q in zip(SITES, signs, strict=True)]
    with run.prepare_at(seed, probes, quiet=True):
        sample = s.law.settle(3, seed, kernel)
    with run.prepare_at(seed, probes, quiet=True):
        s.check_replay(sample, s.law.simulate(3, seed, late=True))
    seals = s.run.check_copies(*sample)
    readings = {}
    for h, _, _ in probes:
        stamp, fields = run.window(sample, h, seals)
        seals.append(stamp)
        readings.update({str(h) + "_" + k: v for k, v in fields.items()})
    file = root / (key + ".npz")
    np.savez_compressed(file, **readings)
    n = sample[0]["passes"]
    print(key, n, flush=True)
    return key, dict(
        setting=setting,
        writes=n,
        strict=sample[0]["strict_repairs"],
        seals=seals,
        full=run.feedback.full_digest(sample),
        file=s.digest(file),
    )


if __name__ == "__main__":
    s.repeat.generate(Path(sys.argv[1]), Path(sys.argv[2]), BOOK, pin(), task=one)
