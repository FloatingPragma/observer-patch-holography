"""Acquire parity/coherence and the existing coast and Fourier panels."""

import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
COAST = run_path(str(HERE.parent / "acquire.py"))
GAIN = COAST["G"]


def launch_meter(initial, start, apply):
    # Demodulate the actual launch. The mirror and one-bin reference are
    # interferometer arms on identically prepared copies before applying a kick.
    demodulated = apply(initial, COAST["KICK"] // 2)
    window = demodulated[start : start + 63]
    even, odd = ((window + sign * window[::-1]) / 2 for sign in (1, -1))
    delayed = np.roll(demodulated, 1)
    assert demodulated[-1] == 0

    def power(y):
        return np.vdot(y, y).real

    def contrast(phase):
        return (
            power(demodulated + phase * delayed) - power(demodulated - phase * delayed)
        ) / 4

    return [
        round(GAIN * x) for x in (power(even), power(odd), contrast(1), contrast(1j))
    ]


def acquire():
    codes = {}
    for mode in (1, 2):
        readings = COAST["instruments"](mode, launch_meter)
        codes.update({f"{mode}/{key}": value for key, value in readings.items()})
    return COAST["record"](codes)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    raw = json.dumps(acquire(), separators=(",", ":"), sort_keys=True).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as stream:
            stream.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print(
        "Two launch tags, free flights and signed impulses reacquired on both mounts."
    )
