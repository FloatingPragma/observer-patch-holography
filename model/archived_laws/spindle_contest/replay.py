"""Replay both contests from the full Python repair using Bloch coordinates."""

from argparse import ArgumentParser
import json
from pathlib import Path
import numpy as np
from ..spindle_projection.replay import archive_math, spindle, loom, Draws, TEST, update
from .generate import ARMS, KEYS


def propose(x, view, flags):
    along = (x * view.conj()).sum(axis=1)
    a = abs(along)
    b = np.linalg.norm(x - view * along[:, None], axis=1)
    z = 2 * flags[:, :, 0] - 1
    transverse = np.sqrt(1 - z * z) * np.cos(2 * np.pi * flags[:, :, 1])
    bid = (a * a - b * b)[:, None] * z + (2 * a * b)[:, None] * transverse
    which = np.arange(len(x)), np.argmax(abs(bid), axis=1)
    return np.where(bid[which] * z[which] > 0, 1, -1)


def instrument(n):
    class Contest(spindle.Spindle):
        def read(self, ask):
            unit = TEST[self.basis[ask]]
            flags = self.source.random((len(unit), 2, 2))
            signs = np.zeros(self.n, np.int8)
            signs[ask] = propose(self.word[ask], unit, flags[:, :n])
            self.word[ask] = update(self.word[ask], unit, signs[ask])
            return signs

    return Contest


def check(root, key, name):
    folder = root / name / "records" / key
    seed = int(key.split("-")[1])
    log, tape, versions = loom.simulate(
        2,
        seed,
        exchange=instrument(ARMS[name]),
        hand_stream=638,
        draws=Draws(np.random.PCG64(seed)),
    )
    if log != json.loads((folder / "home.json").read_bytes()):
        raise ValueError("different settlement")
    for tag, data in (("pass", tape), ("versions", versions)):
        with np.load(folder / (tag + ".npz")) as stored:
            if set(stored.files) != set(data):
                raise ValueError("different packet fields")
            for k, val in data.items():
                np.testing.assert_array_equal(
                    val, stored[k], strict=True, err_msg=key + " " + k
                )
    loom.versions.audit(log, tape, versions)


if __name__ == "__main__":
    p = ArgumentParser(description=__doc__)
    p.add_argument("ldc", type=Path)
    p.add_argument("root", type=Path)
    opt = p.parse_args()
    with archive_math.arithmetic(opt.ldc / "docs/kernel"):
        for key in KEYS:
            for arm in ARMS:
                check(opt.root, key, arm)
                print(key, arm, flush=True)
