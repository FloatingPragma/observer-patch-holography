"""Rerun the quiet two-station laboratory with the four reserved grant programmes."""

import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
MOTION = run_path(str(HERE.parent / "source_motion/read.py"))
PULSES = run_path(str(MOTION["SOURCE"] / "pulse_train/acquire.py"))
PROGRAMMES = ((3,), (9,), (6, 3), (6, 9))


def varying_pulses(*args):
    sequences = {}
    for budgets in PROGRAMMES:
        label = "+".join(map(str, budgets))
        sequence = PULSES["trains"](*args, budgets=budgets, modes=("on_reply",))
        sequences[label] = sequence
    return sequences


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    payload = {
        str(w): PULSES["SOURCE"]["mount"](
            w, continuation=varying_pulses, pending_at_20=False
        )
        for w in (14, 18)
    }
    raw = json.dumps(payload, sort_keys=True, separators=(",", ":")).encode()
    archive = HERE / "books.json.gz"
    if sys.argv[1:]:
        with archive.open("xb") as stream:
            stream.write(gzip.compress(raw, compresslevel=6, mtime=0))
    assert gzip.decompress(archive.read_bytes()) == raw
    print("All four clock and ruler tests reproduced at both widths.")
