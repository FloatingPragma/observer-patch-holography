"""Fresh meters on three matched starts, running Spindle until final consent."""

from concurrent.futures import ProcessPoolExecutor
from hashlib import sha256
import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
from unittest.mock import patch

import numpy as np

from .. import settle

HERE = Path(__file__).parent
ARMS = ("000", "100", "110")
SEED = 202612191811


class Fresh(settle.Openings):
    """Replace loop and close errors only. Leave the old source stream aligned."""

    def __init__(self, rng, arm, independent):
        super().__init__(rng, arm)
        self.independent = independent
        self.counts = [0, 0]

    def normal(self, *, size):
        raw = super().normal(size=size)
        if size == (2, 1920):
            return raw
        self.counts[int(size == 1920)] += 1
        return self.independent.normal(size=size)


def one(work):
    root, path, arm = work
    fresh = np.random.default_rng([SEED, int(arm, 2)])
    used = []

    def instrument(rng, a):
        used.append(Fresh(rng, a, fresh))
        return used[-1]

    with patch.object(settle, "Openings", instrument):
        name, row = settle.one((root, path, arm))
    if len(used) != 1 or used[0].counts != [row["writes"]] * 2:
        raise ValueError("missing detector calls")
    return name, row


def run(repo, target):
    target.mkdir(parents=True, exist_ok=False)
    with TemporaryDirectory() as tmp:
        root = Path(tmp)
        kernel = settle.trial_booking.KERNEL
        location = settle.replies.KERNEL_FILE
        source = subprocess.check_output(
            ["git", "-C", repo, "show", kernel + ":" + location]
        )
        digest = sha256(source).hexdigest()
        if digest != settle.replies.KERNEL_HASH:
            raise ValueError("wrong kernel")
        (root / location).parent.mkdir(parents=True)
        (root / location).write_bytes(source)
        (root / "package.json").write_text('{"type":"module"}')
        with ProcessPoolExecutor(max_workers=3) as pool:
            rows = dict(pool.map(one, [(root, target, a) for a in ARMS]))
    meta = dict(
        kernel=kernel,
        sha256=digest,
        numpy=np.__version__,
        key=settle.KEY,
        plan=sha256((HERE / "PLAN.md").read_bytes()).hexdigest(),
        knobs=settle.KNOBS,
        seed=SEED,
        arms=rows,
    )
    (target / "manifest.json").write_text(
        json.dumps(meta, indent=1, allow_nan=False) + "\n"
    )


if __name__ == "__main__":
    run(Path(sys.argv[1]), Path(sys.argv[2]))
