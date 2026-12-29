"""Resolve the two coasts and Fourier impulses on one free-chamber preparation."""

import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np
from scipy.fft import dst, fft
from scipy.sparse import diags
from scipy.sparse.linalg import expm_multiply

HERE = Path(__file__).resolve().parent
PI = HERE.parents[5]
FREE = run_path(str(PI.parent / "energy_closure/free_modes/acquire.py"))
PULSE, G = FREE["PULSE"], FREE["G"]
M = 8192
KICK = 512
POS = 2**18
MOM = 2**18
WRAP = 2**35
OUT = 2**44


def instruments(mode=1, launch_meter=None):
    x, _, off = PULSE["original_radial"]()
    n = len(x)
    h = x[1] - x[0]
    assert n == 4095 and h == 1 / 16 and off == -128
    eigen = (-2 * off) * (1 - np.cos(np.pi * np.arange(1, n + 1) / (n + 1)))
    half_phase = np.exp(-0.5j * eigen)
    # Free matrix exponential independent of the sine basis.
    tri = diags(
        [off, np.full(n, -2 * off), off], [-1, 0, 1], shape=(n, n), format="csr"
    )
    angular = 2 * np.pi * np.fft.fftfreq(M)

    def evolve(y):
        out = dst(half_phase * dst(y, type=1, norm="ortho"), type=1, norm="ortho")
        direct = expm_multiply(-0.5j * tri, y)
        assert np.linalg.norm(out - direct) < 3e-12
        return out

    def momentum(y):
        f = abs(fft(y, n=M, norm="ortho")) ** 2
        assert abs(f.sum() - 1) < 2e-14
        return np.dot(angular / h, f), f

    def apply(y, bins):
        return y * np.exp(2j * np.pi * bins * (np.arange(n) % M) / M)

    def encode(z):
        return [
            round(G * (abs(z[0] + z[1]) ** 2 - abs(z[0] - z[1]) ** 2) / 2),
            round(G * (abs(z[0] - 1j * z[1]) ** 2 - abs(z[0] + 1j * z[1]) ** 2) / 2),
        ]

    codes = {}
    for k in (0, KICK // 2, KICK):
        standard = np.zeros(n, complex)
        standard[:2] = 1 / np.sqrt(2)
        codes[f"standard/{k}"] = encode(apply(standard, k)[:2])
    for label, start in (("interior", 2016), ("wall", 0)):
        # Same real envelope translated as a whole, then a moving carrier.
        shape = np.sqrt(2 / 64) * np.sin(mode * np.pi * np.arange(1, 64) / 64)
        y = np.zeros(n, complex)
        y[start : start + 63] = shape
        initial = apply(y, -KICK // 2)
        if launch_meter is not None and label == "interior":
            codes["launch"] = launch_meter(initial, start, apply)
        middle = evolve(initial)
        pre = evolve(middle)
        outside = np.ones(n, bool)
        outside[start : start + 63] = False
        support = round(OUT * np.vdot(initial[outside], initial[outside]).real)
        for k in (0, KICK // 2, KICK) if label == "interior" else (0, KICK):
            post = apply(pre, k)
            late = evolve(post)
            end = evolve(late)
            offsets = [
                round(POS * np.dot(x - x[start + 31], abs(z) ** 2))
                for z in (initial, middle, pre, late, end)
            ]
            spectra = [momentum(z) for z in (initial, middle, pre, post, late, end)]
            p = [round(MOM * a) for a, _ in spectra]
            assert np.max(abs(spectra[3][1] - np.roll(spectra[2][1], k))) < 5e-14
            overflow = spectra[2][1][M // 2 - k : M // 2].sum()
            assert np.max(abs(abs(pre) ** 2 - abs(post) ** 2)) < 2e-15
            readings = [*offsets, *p, round(WRAP * overflow), support]
            assert max(map(abs, readings)) < 2**23
            codes[f"{label}/{k}"] = readings
    return codes


def record(codes=None):
    if codes is None:
        codes = instruments()
    earlier = json.loads((FREE["CH"] / "books.json").read_bytes())["arms"]
    result = {}
    for level in (4, 202):
        (commission,) = [
            r["books"]
            for r in earlier
            if r["level"] == level and r["label"] == "original"
        ]
        result[str(level)] = {
            key: PULSE["capture"](level, words, commission)
            for key, words in codes.items()
        }
    return result


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    raw = json.dumps(record(), separators=(",", ":"), sort_keys=True).encode()
    dest = HERE / "books.json.gz"
    if sys.argv[1:] and not dest.exists():
        with dest.open("xb") as stream:
            stream.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(dest.read_bytes()) == raw
    print(
        "Free packet position, momentum and independent phase standards reacquired on both mounts."
    )
