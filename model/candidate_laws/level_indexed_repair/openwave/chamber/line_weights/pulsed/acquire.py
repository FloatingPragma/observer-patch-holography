"""Drive a single dipole packet, and transmit spatial measurements of each prepared output."""

import argparse
from fractions import Fraction
import gzip
import json
from math import inf, nextafter
from pathlib import Path
import runpy
import sys

import numpy as np
from scipy.linalg import solve_banded

HERE = Path(__file__).resolve().parent
LAW = HERE.parents[3]
sys.path.insert(0, str(LAW / "experiments/energy_closure"))
from acquire import capture, original_radial  # noqa: E402

OPTICAL = runpy.run_path(str(HERE.parent / "read.py"))
TAPS = np.array([8, 56, 160, 320]) - 1
GAIN = (2**23 - 1, 2**30, 2**28, 2**26)
GAMMA = 1 / 16384
ORDER = 3


def pump(diagonal, off, source, centre):
    # The causal convolution of three exponentially damped stages. Each stage
    # maps x to gamma*(gamma+i*(H-centre))^-1 x in the rotating frame.
    ab = np.zeros((3, len(source)), dtype=complex)
    ab[0, 1:] = ab[2, :-1] = 1j * off
    ab[1] = GAMMA + 1j * (diagonal - centre)
    y = source.astype(complex)
    error = 0.0
    for _ in range(ORDER):
        rhs = GAMMA * y
        y = solve_banded((1, 1), ab, rhs)
        residual = ab[1] * y - rhs
        residual[:-1] += ab[0, 1:] * y[1:]
        residual[1:] += ab[2, :-1] * y[:-1]
        # The inverse norm is at most 1/gamma for a real symmetric H.
        error += np.linalg.norm(residual) / GAMMA
    assert error < 2e-8
    return y


def encode(components, shape, tap_gains=1.0, analog=False):
    # Separate meters use spatial differences, radial density, and interference
    # at local apertures. No final energy or frequency is sent to the reader.
    power = sum(np.vdot(y, y).real for y in components.values())
    power_code = GAIN[0] * power if analog else round(GAIN[0] * power)
    if power < 1e-6:
        return [power_code] + [0] * 14
    states = {ell: y / np.sqrt(power) for ell, y in components.items()}
    j = np.arange(1, len(shape) + 1)
    gradient = sum(
        0.5
        * (
            np.vdot(
                np.diff(y, prepend=0, append=0), np.diff(y, prepend=0, append=0)
            ).real
            + ell * (ell + 1) * np.sum(abs(y / j) ** 2)
        )
        for ell, y in states.items()
    )
    radial = sum(np.dot(shape, abs(y) ** 2) for y in states.values())
    result = [power_code, GAIN[1] * gradient, GAIN[2] * radial]
    s = states.get(0, np.zeros(len(j), dtype=complex))[TAPS]
    d = states.get(2, np.zeros(len(j), dtype=complex))[TAPS]
    # A phase comparison to the first s tap and two independent s +/- d apertures.
    for values in (
        np.real(np.conj(s[0]) * s) * tap_gains,
        abs(s + d) ** 2 / 2,
        abs(s - d) ** 2 / 2,
    ):
        result.extend(GAIN[3] * values)
    assert all(-(2**23) <= x < 2**23 for x in result)
    return result if analog else [round(value) for value in result]


def lowest_reference(diagonal, off, reference, spread):
    # Count eigenvalues below an exactly representable cut using outward
    # enclosures of the scalar LDL pivots. The installed diagonal is the input.
    cut = -3 / 32
    lower = upper = 1.0
    negative = 0
    for i, item in enumerate(diagonal):
        center = float(item) - cut
        lo = nextafter(center, -inf)
        hi = nextafter(center, inf)
        if i:
            lo = nextafter(lo - nextafter(off**2 / lower, inf), -inf)
            hi = nextafter(hi - nextafter(off**2 / upper, -inf), inf)
        assert hi < 0 or lo > 0
        negative += int(hi < 0)
        lower, upper = lo, hi
    assert negative == 1 and cut - reference > 0.02
    # Above the cut, distance from the mean is at least cut-reference.
    # The allowance covers the double-precision tridiagonal matvec and dot.
    assert ((spread + 2e-12) / (cut - reference)) ** 2 < 2e-20


def exposures(
    tail=False, seed=32, *, detune=0.0, tap_gains=1.0, analog=False, sensor=None
):
    r, p, off = original_radial()
    j = np.arange(1, len(r) + 1)
    shape = runpy.run_path(str(HERE.parents[1] / "bands.py"))["unit_potential"](j)
    assert np.allclose(p, 256 + 256 / j**2 - 16 * shape, rtol=0, atol=2e-13)
    if tail:
        p = p + 0.04 * (r >= 20)
    # One localized input at the earlier bin-32 aperture. Each relaxation
    # stage uses the same nearest-neighbour p-sector chamber, with no mode list.
    cooler = np.zeros((3, len(r)))
    cooler[0, 1:] = cooler[2, :-1] = off
    cooler[1] = p + 0.26
    initial = np.zeros_like(r)
    initial[seed - 1] = 1
    for _ in range(108):
        initial = solve_banded((1, 1), cooler, initial)
        initial /= np.linalg.norm(initial)
    applied = p * initial
    applied[1:] += off * initial[:-1]
    applied[:-1] += off * initial[1:]
    reference = np.vdot(initial, applied).real
    spread = np.linalg.norm(applied - reference * initial)
    lowest_reference(p, off, reference, spread)
    packet = r * initial
    # Bound the drive error from using its mean phase instead of propagating
    # the reference exactly at every delay. The pulse has mean delay ORDER/gamma.
    assert spread * (ORDER / GAMMA) * max(r) / np.linalg.norm(packet) < 5e-7
    packet = packet / np.linalg.norm(packet)
    weights = {0: np.sqrt(5 / 9), 2: np.sqrt(4 / 9)}
    red = OPTICAL["red_frequency"](OPTICAL["books"]()["fillable"])
    arms = {} if tail else {"p reference": encode({1: initial}, shape)}
    for n, sense, d_sign, label in (
        (3, 1, 1, "red"),
        (4, 1, 1, "higher"),
        (5, 1, 1, "level 5"),
        (6, 1, 1, "level 6"),
        (3, -1, 1, "negative red"),
        (4, -1, 1, "negative higher"),
        (4, 1, -1, "higher d reversed"),
    ):
        if tail and (sense < 0 or d_sign < 0):
            continue
        ratio = (Fraction(1, 4) - Fraction(1, n**2)) / Fraction(5, 36)
        centre = (
            reference + sense * float(Fraction(4, 3) * red * ratio) + GAMMA * detune
        )
        output = {}
        for ell, amplitude in weights.items():
            diagonal = p + (ell * (ell + 1) / 2 - 1) / r**2
            source = amplitude * packet * (d_sign if ell == 2 else 1)
            output[ell] = pump(diagonal, off, source, centre)
        if tail:
            arms[label] = [
                round(GAIN[0] * sum(np.vdot(y, y).real for y in output.values()))
            ]
        elif sensor is not None:
            arms[label] = sensor(output, shape)
        else:
            arms[label] = encode(output, shape, tap_gains, analog)
    if not tail:
        arms["pump off"] = encode({0: packet * 0}, shape)
    return arms


def acquire(tail):
    arms = exposures(tail)
    if not tail:
        for seed in (8, 128):
            assert arms == exposures(seed=seed)
    prior = json.loads((HERE.parents[1] / "books.json").read_bytes())["arms"]
    result = {}
    for level in (4, 202):
        (commission,) = [
            a["books"]
            for a in prior
            if a["level"] == level and a["label"] == "original"
        ]
        result[str(level)] = {
            label: capture(level, codes, commission) for label, codes in arms.items()
        }
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        raise SystemExit("Enable assertions for acquisition.")
    for tail, name in [(False, "books.json.gz"), (True, "tail-books.json.gz")]:
        filename = HERE / name
        raw = json.dumps(acquire(tail), sort_keys=True, separators=(",", ":")).encode()
        if args.record and not filename.exists():
            with filename.open("xb") as out:
                out.write(gzip.compress(raw, mtime=0))
        assert gzip.decompress(filename.read_bytes()) == raw
    print("Original and altered-tail preparations reproduced at Levels 4 and 202.")
