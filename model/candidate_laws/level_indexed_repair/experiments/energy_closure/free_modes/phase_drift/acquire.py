"""Transmit phase drifts and complementary one-bin path readings through the native carrier."""

import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np
from scipy.fft import dst
from scipy.linalg import eigh_tridiagonal

HERE = Path(__file__).resolve().parent
FREE = run_path(str(HERE.parent / "acquire.py"))
EARLIER = run_path(str(HERE.parent / "read.py"))
PULSE, G = FREE["PULSE"], FREE["G"]
COAST = (
    FREE["LAW"]
    / "experiments/particle_identification/energy/rest_pair/isotope/spatial/differential_recoil/free_coast"
)


def fields():
    radii, _, off = PULSE["original_radial"]()
    n = len(radii)
    source = np.zeros(n)
    source[0] = 1
    diagonal = np.full(n, -2 * off)
    q = np.pi * np.arange(1, n + 1) / (n + 1)
    # The stable sine-square form avoids loss at small wave number.
    free = -4 * off * np.sin(q / 2) ** 2
    standard = 5040 * (np.arange(1, n + 1) / 256) ** 2
    standard /= np.sqrt(512**2 + standard) + 512
    previous = json.loads(gzip.decompress((HERE.parent / "books.json.gz").read_bytes()))
    result = {}
    for label, spectrum in (("free", free), ("standard", standard)):
        coarse = EARLIER["decode"](previous["4"][label]["books"]["Ada"])
        words = []
        for i, centre in enumerate(FREE["CENTRES"][:4]):
            y = PULSE["pump"](diagonal, off, source, centre)
            y /= np.linalg.norm(y)
            coeff = dst(y, type=1, norm="ortho")
            power = abs(coeff) ** 2
            peak = int(power.argmax())
            words.extend([peak + 1, round(G * power[peak])])
            if label == "free":
                exact = eigh_tridiagonal(
                    diagonal,
                    np.full(n - 1, off),
                    select="i",
                    select_range=(peak, peak),
                    eigvals_only=True,
                )[0]
                assert abs(exact - spectrum[peak]) < 4e-13
            midpoint = sum(coarse[i][1]) / 2
            reference = round(midpoint * 1024) / 1024
            for dwell in (64, 256):
                evolved = dst(
                    coeff * np.exp(-1j * dwell * (spectrum - reference)),
                    type=1,
                    norm="ortho",
                )
                signal = np.vdot(y, evolved)
                direct = np.dot(power, np.exp(-1j * dwell * (spectrum - reference)))
                assert abs(signal - direct) < 4e-14
                words.extend([round(G * signal.real), round(-G * signal.imag)])
        result[label] = words

    # Same unit-norm launch aperture and impulse as the independent coast books.
    j = np.arange(n)
    initial = np.zeros(n, complex)
    initial[2016:2079] = np.sqrt(2 / 64) * np.sin(np.pi * np.arange(1, 64) / 64)
    initial *= np.exp(-2j * np.pi * 256 * (j % 8192) / 8192)
    pre = dst(
        dst(initial, type=1, norm="ortho") * np.exp(-1j * free), type=1, norm="ortho"
    )

    def ports(packet):
        # Zero extension retains both ends of the one-bin shifted copy.
        left = np.pad(packet, (0, 1))
        right = np.pad(packet, (1, 0))
        a = np.linalg.norm(left + 1j * right) ** 2 / 4
        b = np.linalg.norm(left - 1j * right) ** 2 / 4
        assert abs(a + b - 1) < 3e-14
        return [round(G * a), round(G * b)]

    result["traveller"] = ports(initial)
    for kick in (0, 256, 512):
        post = pre * np.exp(2j * np.pi * kick * (j % 8192) / 8192)
        result["traveller"].extend(ports(post))
    return result


def record():
    instruments = fields()
    earlier = json.loads((FREE["CH"] / "books.json").read_text())["arms"]
    result = {}
    for level in (4, 202):
        (books,) = [
            r["books"]
            for r in earlier
            if r["level"] == level and r["label"] == "original"
        ]
        result[str(level)] = {
            name: PULSE["capture"](level, codes, books)
            for name, codes in instruments.items()
        }
    return result


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    raw = json.dumps(record(), sort_keys=True, separators=(",", ":")).encode()
    dest = HERE / "books.json.gz"
    if sys.argv[1:] and not dest.exists():
        with dest.open("xb") as stream:
            stream.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(dest.read_bytes()) == raw
    print(
        "Long-wave phase and moving-packet interferometer books reproduced on both mounts."
    )
