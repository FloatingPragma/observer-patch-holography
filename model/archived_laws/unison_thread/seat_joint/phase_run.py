"""Full Thread settlements at fixed offers with independent sharp hand draws."""

from hashlib import sha256
import json
from math import sqrt
from pathlib import Path
import sys
from types import SimpleNamespace
from unittest.mock import patch

import numpy as np

from ...unison_spindle import law as spindle
from . import run

HERE = run.HERE
VIEW = HERE / "phase_view"
FORECASTS = json.loads((HERE / "prediction.json").read_bytes())
BOOK = {f"{i:04}": (i // 128, i) for i in range(1280)}
RECEIVERS = [0, 319, 105, 107, 110]
s = run.s


def pin():
    return dict(
        **run.pin(),
        phase=s.digest(HERE / "PHASE_PLAN.md"),
        probabilities=s.digest(HERE / "prediction.json"),
        reader=s.digest(HERE / "predict.py"),
    )


def execute(kernel, setting, stream=187):
    arm, i = setting
    source = []

    def initialize(head, flag, rng):
        if source or not isinstance(rng, np.random.Generator):
            raise RuntimeError("hand stream")
        source.append(i)
        return spindle.Spindle(
            head, flag, np.random.default_rng([run.SEED, 638, stream, i])
        )

    special = SimpleNamespace(Spindle=initialize, HERE=spindle.HERE)
    phase = FORECASTS[arm]["phase"] if arm >= 2 else None
    with (
        patch.object(run.old.feedback.shuttle, "spindle", special),
        run.opening(("mask", 4 if arm == 1 else 0), phase=phase),
    ):
        result = (
            s.law.settle(2, run.SEED, kernel)
            if kernel
            else s.law.simulate(2, run.SEED, late=True)
        )
    if source != [i]:
        raise RuntimeError("hand delivery")
    return result


def common(sample):
    log, tape, _ = sample
    h = sha256(json.dumps(log, sort_keys=True).encode())
    for col in sorted(tape):
        a = tape[col].copy()
        if col in ("lo", "hi"):
            a[2, 310] = 0.0
        h.update(col.encode())
        h.update(a.tobytes())
    return h.hexdigest()


def one(job, *, stream=187):
    kernel, root, key, setting = job
    sample = execute(kernel, setting, stream)
    s.check_replay(sample, execute(None, setting, stream))
    seals = s.run.check_copies(*sample)
    for site in RECEIVERS[2:] + ([104] if stream == 188 else []):
        info, tape, sign, seal = s.law.deliver(*sample, site)
        if (
            "seed" in info
            or seal["receiver"] != site
            or seal["active_sha256"] != seals[0]["active_sha256"]
        ):
            raise ValueError("different packets")
        seals.append(seal)
    lo, hi = tape["lo"][2, 310], tape["hi"][2, 310]
    if abs((lo - hi) / sqrt(12) - FORECASTS[setting[0]]["phase"]) > 1.0e-12:
        raise ValueError("wrong phase")
    if info["passes"] != 21 or sign[3, 110] not in (-1, 1):
        raise ValueError("changed event")
    path = root / (key + ".npz")
    np.savez_compressed(
        path,
        hand=(sample[2]["hand"] if stream == 188 else sign).astype("i1"),
        offers=np.array([lo, hi]),
    )
    if int(key) % 64 == 0:
        print(key, flush=True)
    return key, dict(
        setting=setting,
        common=common(sample),
        writes=info["passes"],
        seals=seals,
        file=s.digest(path),
        full=run.old.feedback.full_digest(sample),
    )


if __name__ == "__main__":
    folder = Path(sys.argv[2])
    s.repeat.generate(Path(sys.argv[1]), folder, BOOK, pin(), task=one)
    meta = json.loads((folder / "manifest.json").read_bytes())["cases"]
    if len({t["common"] for t in meta.values()}) != 1:
        raise RuntimeError("unmatched backgrounds")
    run.old.packet.pack(folder, Path(sys.argv[3]), BOOK)
