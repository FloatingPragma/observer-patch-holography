"""Use the existing phase instrument and paid carrier on the half-spaced box."""
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np
from scipy.fft import dst
from scipy.sparse import diags
from scipy.sparse.linalg import expm_multiply

HERE = Path(__file__).resolve().parent
FREE = run_path(str(HERE.parent / "acquire.py"))


def record():
    radial, _, off = FREE["PULSE"]["original_radial"]()
    n = 2 * (len(radial) + 1) - 1
    assert n == 8191
    j = np.arange(1, n + 1)
    modes = np.array([256, 768, 1280])
    packets = np.sqrt(2 / (n + 1)) * np.sin(np.pi * np.outer(j, modes) / (n + 1))
    coeff = dst(packets, type=1, norm="ortho", axis=0)
    power = np.abs(coeff) ** 2
    pick = power.argmax(axis=0)
    # Restore the original coefficient of the second derivative in physical units.
    off *= 4
    kinetic = diags([off, -2 * off, off], [-1, 0, 1], shape=(n, n), format="csr")
    # Independent massive positive control, in the unchanged physical box and dwell.
    x = 5040 * (j / 256) ** 2
    reference = x / (np.sqrt(512**2 + x) + 512)
    arms = {}
    gain = FREE["G"]
    for name in ("free", "standard"):
        readings = [pick + 1, np.rint(gain * power[pick, np.arange(len(pick))])]
        for dwell in (FREE["T"], FREE["T"] / 2):
            if name == "free":
                evolved = expm_multiply((-1j * dwell) * kinetic, packets)
            else:
                evolved = dst(coeff * np.exp(-1j * dwell * reference[:, None]),
                              type=1, norm="ortho", axis=0)
            amplitudes = np.sum(packets * evolved, axis=0)
            readings.append(np.rint(-gain * amplitudes.imag))
        arms[name] = np.column_stack(readings).astype(int).ravel().tolist()
    prior = json.loads((FREE["CH"] / "books.json").read_bytes())["arms"]
    data = {}
    for level in (4, 202):
        (comm,) = [r["books"] for r in prior if r["level"] == level and r["label"] == "original"]
        data[str(level)] = {s: FREE["PULSE"]["capture"](level, codes, comm)
                            for s, codes in arms.items()}
    return data


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    raw = json.dumps(record(), sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as stream:
            stream.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("Refined free and massive records on complete Level 4 and bounded Level 202.")
