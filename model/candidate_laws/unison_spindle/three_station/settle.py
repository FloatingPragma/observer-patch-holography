"""Complete Spindle settlements with three one-home inputs and a bypass control."""

from concurrent.futures import ProcessPoolExecutor
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
from unittest.mock import patch

import numpy as np
from scipy.special import ndtr, ndtri

from .. import law, trial_booking
from ..causal_clock import replies
from ...unison import versions

KEY = "L3-1804"
ARMS = tuple("".join(x) for x in product("01", repeat=3))
# Write, edge, opening index (lower/upper), probability shift.
# Fixed after checking the three original input quantiles. The allocation,
# all later choices, analogue readings, signs and consent remain live.
KNOBS = ((199, 1722, 0, 1 / 2), (200, 809, 0, 1 / 2), (201, 135, 1, 9 / 32))


BYPASS = ((199, 323, 1, 1 / 4), (200, 323, 1, 1 / 4))


class Openings:
    def __init__(self, rng, arm):
        self.rng = rng
        self.write = 0
        self.arm = arm
        self.knobs = KNOBS + BYPASS[: len(arm) - 3]
        self.audit = []

    def __getattr__(self, name):
        return getattr(self.rng, name)

    def normal(self, *, size):
        x = self.rng.normal(size=size)
        if size == (2, 1920):
            self.write += 1
            for bit, (t, e, i, d) in zip(self.arm, self.knobs, strict=True):
                if self.write == t:
                    original = x[i, e]
                    if bit == "1":
                        x[i, e] = ndtri((ndtr(original) + d) % 1.0)
                    self.audit.append([original, x[i, e], x[1 - i, e]])
        elif size not in ((642, 4), 1920):
            raise ValueError("different law or level")
        return x


def one(job):
    kernel, target, arm = job
    seed = int(KEY.split("-")[1])
    original = np.random.default_rng
    stream = Openings(original(seed), arm)

    def inputs(tag):
        return stream if tag == seed else original(tag)

    with patch.object(np.random, "default_rng", inputs):
        log, tape, book = law.settle(3, seed, kernel)
    if stream.write != log["passes"] or log["schedules_checked"] != 2:
        raise ValueError("incomplete run")
    versions.audit(log, tape, book)
    folder = target / arm[:3]
    folder.mkdir(parents=True, exist_ok=False)
    (folder / "home.json").write_text(
        json.dumps(log, sort_keys=True, separators=(",", ":")) + "\n"
    )
    np.savez_compressed(folder / "pass.npz", **tape)
    np.savez_compressed(folder / "versions.npz", **book)
    record = dict(
        writes=stream.write,
        audit=stream.audit,
        files={f: trial_booking.digest(folder / f) for f in trial_booking.FILES},
    )
    print(arm, stream.write, flush=True)
    return arm[:3], record


def run(repo, target, bypass=0):
    with TemporaryDirectory() as folder:
        root = Path(folder)
        source = subprocess.check_output(
            [
                "git",
                "-C",
                repo,
                "show",
                trial_booking.KERNEL + ":" + replies.KERNEL_FILE,
            ]
        )
        if sha256(source).hexdigest() != replies.KERNEL_HASH:
            raise ValueError("different kernel")
        (root / replies.KERNEL_FILE).parent.mkdir(parents=True)
        (root / replies.KERNEL_FILE).write_bytes(source)
        (root / "package.json").write_text('{"type":"module"}')
        with ProcessPoolExecutor(max_workers=3) as pool:
            arms = dict(pool.map(one, [(root, target, a + "1" * bypass) for a in ARMS]))
    return dict(
        kernel=trial_booking.KERNEL,
        sha256=replies.KERNEL_HASH,
        numpy=np.__version__,
        key=KEY,
        knobs=KNOBS + BYPASS[:bypass],
        arms=arms,
    )


if __name__ == "__main__":
    out = Path(sys.argv[2])
    meta = run(Path(sys.argv[1]), out, sys.argv[3:].count("--bypass"))
    (out / "manifest.json").write_text(
        json.dumps(meta, indent=1, allow_nan=False) + "\n"
    )
