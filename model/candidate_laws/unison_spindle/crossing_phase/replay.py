"""Independently replay every new Spindle detector run through delivery."""

from argparse import ArgumentParser
from concurrent.futures import ProcessPoolExecutor
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from ...spindle_projection import replay as control
from .generate import KEYS
from .records import panel


class Complement(control.spindle.Spindle):
    def read(self, ask):
        # Compute the two complex projections directly. Reset on either outcome.
        x = self.word[ask]
        p = (
            abs(
                (x[:, 0] + np.where(self.basis[ask], 1.0, -1j) * x[:, 3]) / np.sqrt(2.0)
            )
            ** 2
        )
        if not (np.isfinite(p) & (p <= 1 + 1e-10)).all():
            raise ArithmeticError("bad sign probability")
        s = np.zeros(self.n, dtype=np.int8)
        s[ask] = np.where(self.source.random(len(p)) < p, 1, -1)
        self.word[ask] = control.TEST[0]
        return s


def independent(root, key, stream=639):
    directory = root / "records" / key
    seed = int(key.split("-")[1])
    log, tape, versions = control.loom.simulate(
        2,
        seed,
        exchange=Complement,
        hand_stream=stream,
        draws=control.Draws(np.random.PCG64(seed)),
    )
    if log != json.loads((directory / "home.json").read_bytes()):
        raise ValueError("different settlement")
    for name, obj in (("pass", tape), ("versions", versions)):
        with np.load(directory / (name + ".npz"), allow_pickle=False) as stored:
            if set(stored.files) != set(obj):
                raise ValueError("record fields")
            for k, v in obj.items():
                np.testing.assert_array_equal(
                    v, stored[k], strict=True, err_msg=key + " " + k
                )
    control.loom.versions.audit(log, tape, versions)
    return panel.receive(root, key)[0]


def run(args):
    root, kernel, keys = args
    rows = {}
    with control.archive_math.arithmetic(kernel):
        for i, key in enumerate(keys):
            rows[key] = independent(root, key)
            if i % 16 == 0:
                print(key, flush=True)
    return rows


def replay(root, kernel, workers):
    with ProcessPoolExecutor(max_workers=workers) as pool:
        blocks = pool.map(
            run, [(root, kernel, KEYS[i::workers]) for i in range(workers)]
        )
        rows = {k: v for block in blocks for k, v in block.items()}
    if set(rows) != set(KEYS):
        raise ValueError("incomplete replay")
    raw = (json.dumps(rows, sort_keys=True, indent=2) + "\n").encode()
    (root / "manifest.json").write_bytes(raw)
    return sha256(raw).hexdigest()


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("root", type=Path)
    cli.add_argument("kernel", type=Path)
    cli.add_argument("--workers", type=int, default=3)
    opt = cli.parse_args()
    print(replay(opt.root, opt.kernel, opt.workers))
