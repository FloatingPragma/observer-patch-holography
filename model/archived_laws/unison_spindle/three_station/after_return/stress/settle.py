"""Recheck the three histories and a repeat with independent meter sources."""

from concurrent.futures import ProcessPoolExecutor
from hashlib import sha256
import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
from unittest.mock import patch

import numpy as np

from .. import confirm
from ... import settle

HERE = Path(__file__).parent
CASES = ("000", "100", "1001", "1001")
SEED = 202612191818


def sample(args):
    kernel, output, index = args
    word = CASES[index]
    target = output / str(index)
    target.mkdir()
    factory = np.random.default_rng
    source = confirm.Fresh(factory(1804), word, factory([SEED, index]))

    def rng(tag):
        return source if tag == 1804 else factory(tag)

    with patch.object(np.random, "default_rng", rng):
        log, tape, book = settle.law.settle(3, 1804, kernel)
    if (
        source.counts != [316, 316]
        or log["passes"] != 316
        or log["schedules_checked"] != 2
    ):
        raise ValueError("not settled as expected")
    settle.versions.audit(log, tape, book)
    (target / "home.json").write_text(
        json.dumps(log, sort_keys=True, separators=(",", ":")) + "\n"
    )
    np.savez_compressed(target / "pass.npz", **tape)
    np.savez_compressed(target / "versions.npz", **book)
    return str(index), dict(
        files={
            f: settle.trial_booking.digest(target / f)
            for f in settle.trial_booking.FILES
        },
        arm=word,
        audit=source.audit,
        writes=source.write,
    )


def run(repo, output):
    output.mkdir(parents=True, exist_ok=False)
    with TemporaryDirectory() as tmp:
        root = Path(tmp)
        kernel = settle.trial_booking.KERNEL
        path = settle.replies.KERNEL_FILE
        source = subprocess.check_output(
            ["git", "-C", repo, "show", kernel + ":" + path]
        )
        digest = sha256(source).hexdigest()
        if digest != settle.replies.KERNEL_HASH:
            raise ValueError("wrong kernel")
        (root / path).parent.mkdir(parents=True)
        (root / path).write_bytes(source)
        (root / "package.json").write_text('{"type":"module"}')
        jobs = [(root, output, i) for i in range(4)]
        with ProcessPoolExecutor(max_workers=3) as pool:
            arms = dict(pool.map(sample, jobs))
    data = dict(
        plan=settle.trial_booking.digest(HERE / "PLAN.md"),
        seed=SEED,
        kernel=kernel,
        sha256=digest,
        numpy=np.__version__,
        key=settle.KEY,
        arms=arms,
    )
    (output / "manifest.json").write_text(json.dumps(data, indent=1) + "\n")


if __name__ == "__main__":
    run(*map(Path, sys.argv[1:]))
