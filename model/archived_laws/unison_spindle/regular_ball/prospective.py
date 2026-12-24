"""Generate complete Spindle histories and select by power before reading targets."""

import argparse
import json
from pathlib import Path
import subprocess

import numpy as np

from ...unison_loom import relativity as kg
from .. import clock_trial, trial_booking
from ..causal_clock import records
from ..paired_signals import standalone
from ..wall_clock import replication
from . import floor, history

KEYS = [f"L2-{781093 + 1000 * i}" for i in range(32)]


def design(info, delta):
    n = min(24, len(delta) - 1)
    table = records.words(info, kg.layout(info))
    gain = table[:, :, 2] - table[:, :, 0]
    inst = kg.instrument(info)
    # Only the opening differences enter the conditional prediction.
    model, price, _, err = floor.prior(info, delta, inst, gain, n)
    w, _, m, cov, _ = history.settings(gain, inst, model, price, [2, 3])
    if not np.any(w):
        return dict(score=0.0, check=err)
    z = w @ (m[:, None] - price) / np.sqrt(w @ cov @ w)
    return dict(score=float(min(z)), expected=z.tolist(), weights=w.tolist(), check=err)


def write(path, data):
    raw = (json.dumps(data, indent=2, allow_nan=False) + "\n").encode()
    if path.exists():
        if path.read_bytes() != raw:
            raise ValueError("existing report differs")
    else:
        path.write_bytes(raw)


def generate(ldc, base):
    standalone.run(base, ldc, KEYS)
    book = {}
    for key in KEYS:
        folder = base / "records" / key
        subprocess.run(
            ["node", ldc / "tools/unison.mjs", "verify", folder, "--law", "spindle"],
            check=True,
        )
        log = json.loads((folder / "home.json").read_bytes())
        if key != f"L2-{log['seed']}" or log["level"] != 2:
            raise ValueError("different booking")
        book[key] = replication.read(base, key)[0]
    write(base / "manifest.json", book)
    return book


def select(base, book):
    results = {}
    for key, row in book.items():
        info, tape, _ = clock_trial.read(base, key, row)
        results[key] = design(info, tape["lo"] - tape["hi"])
    chosen = max(KEYS, key=lambda k: results[k]["score"])
    selection = dict(
        kernel=standalone.KERNEL,
        manifest=trial_booking.digest(base / "manifest.json"),
        chosen=chosen,
        designs=results,
    )
    write(base / "selection.json", selection)
    print(chosen, results[chosen]["score"], selection["manifest"], flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("ldc", type=Path)
    parser.add_argument("base", type=Path)
    args = parser.parse_args()
    select(args.base, generate(args.ldc, args.base))
