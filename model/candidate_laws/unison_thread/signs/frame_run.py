"""Generate the new sphere. Export electrical predictors and loop answers separately."""

from pathlib import Path
import sys
import json
import numpy as np

from .. import window
from ..caps import repeat
from . import read, rerun, select

HERE = select.HERE
BASE = HERE / "frame"
KEY = "ordinary"
SEED = 1602002


def pin():
    return dict(
        collider=rerun.run.booking.KERNEL,
        kernel=rerun.run.KERNEL_HASH,
        seed=SEED,
        level=2,
        plan=select.digest(HERE / "FRAME_PLAN.md"),
    )


def get(root):
    manifest = json.loads((root / "manifest.json").read_bytes())
    if any(manifest[k] != v for k, v in pin().items()) or list(manifest["cases"]) != [
        KEY
    ]:
        raise ValueError("wrong booking")
    row = manifest["cases"][KEY]
    if row["edge"] is not None or row["writes"] < 11:
        raise ValueError("ineligible opening")
    info, tape = read.deliver(root / KEY, row)
    head, values = window.through(info, tape, 11)
    return (
        head,
        dict(lab=values["lab"], lo=values["lo"][:1], hi=values["hi"][:1]),
        tape["rate"][:11],
    )


def opening(root, target):
    head, tape, _ = get(root)
    target.mkdir(exist_ok=False, parents=True)
    (target / "manifest.json").write_bytes((root / "manifest.json").read_bytes())
    (target / "contacts.json").write_text(
        json.dumps(head, sort_keys=True, separators=(",", ":")) + "\n"
    )
    np.savez_compressed(target / "opening.npz", **tape)


def inputs():
    with np.load(BASE / "opening.npz") as t:
        return json.loads((BASE / "contacts.json").read_bytes()), dict(t)


def reveal(root, path):
    if not (BASE / "forecast.json").is_file():
        raise ValueError("missing forecast")
    head, tape, rate = get(root)
    ref, first = inputs()
    if ref != head or select.digest(root / "manifest.json") != select.digest(
        BASE / "manifest.json"
    ):
        raise ValueError("wrong delivery")
    for k in tape:
        np.testing.assert_array_equal(tape[k], first[k])
    np.save(path, rate, allow_pickle=False)


if __name__ == "__main__":
    mode = sys.argv[1]
    a, b = map(Path, sys.argv[2:])
    if mode == "run":
        repeat.generate(a, b, {KEY: (2, SEED, None)}, pin(), task=rerun.one)
    elif mode == "first":
        opening(a, b)
    elif mode == "answers":
        reveal(a, b)
    else:
        raise ValueError(mode)
