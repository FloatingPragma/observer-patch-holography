"""Ordinary random settlement and a separate experiment reversing first signs."""

import json
import sys
from pathlib import Path
import numpy as np
from . import read, select, rerun
from .. import window
from ..caps import repeat

HERE = select.HERE
HOME = HERE / "wave"
SEED = 1602001
N = 11


def pin(mode):
    m = dict(
        collider=rerun.run.booking.KERNEL,
        kernel=rerun.run.KERNEL_HASH,
        plan=select.digest(HERE / "WAVE_PLAN.md"),
        level=2,
        seed=SEED,
        mode=mode,
    )
    if mode == "swap":
        m.update(forecast=select.digest(HOME / "forecast.json"))
    elif mode != "ordinary":
        raise ValueError(mode)
    return m


def deliver(root, mode):
    path = root / "manifest.json"
    data = json.loads(path.read_bytes())
    if data != {**pin(mode), "cases": {mode: data["cases"][mode]}}:
        raise ValueError("wrong manifest")
    info, tape = read.deliver(root / mode, data["cases"][mode])
    head, columns = window.through(info, tape, N)
    return head, columns, tape["close"][:10], tape["rate"][:N]


def record(root, target):
    target.mkdir(parents=True, exist_ok=False)
    head, columns, close, _ = deliver(root, "ordinary")
    (target / "manifest.json").write_bytes((root / "manifest.json").read_bytes())
    (target / "contacts.json").write_text(
        json.dumps(head, sort_keys=True, separators=(",", ":")) + "\n"
    )
    np.savez_compressed(
        target / "first.npz",
        lab=columns["lab"],
        lo=columns["lo"][:1],
        hi=columns["hi"][:1],
        close=close,
    )


if __name__ == "__main__":
    mode = sys.argv[1]
    if mode == "export":
        record(*map(Path, sys.argv[2:]))
    else:
        meta = pin(mode)
        edges = (
            None
            if mode == "ordinary"
            else json.loads((HOME / "forecast.json").read_bytes())["edges"]
        )
        if edges == []:
            raise ValueError("empty intervention")
        repeat.generate(
            Path(sys.argv[2]),
            Path(sys.argv[3]),
            {mode: (2, SEED, edges)},
            meta,
            task=rerun.one,
        )
