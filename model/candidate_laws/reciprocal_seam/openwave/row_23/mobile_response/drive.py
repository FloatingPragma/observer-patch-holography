"""Evolve the complete scheduled pulse histories. Do not filter any output line."""

import argparse
import json
import math
from pathlib import Path

import numpy as np
from scipy.linalg import eigh_tridiagonal

from .circuits import HERE, digest, read

OUT = HERE / "records.json"
FREQ = (0.2, 0.4, 0.7, 1.1)
WINDOWS = ((64, 1), (128, 1), (64, 0.5))
WIDTH = (0.001, 0.0005)
WORK = 10**11
CLOCK = 10**20


def timer(t):
    """Independent bright fraction on a matched vacant/neutral dimer."""
    p = round(CLOCK * math.sin(t / 2) ** 2)
    return p, 2 * math.asin(math.sqrt(p / CLOCK))


def prepare(t, step, omega):
    # The sign is the orientation of a full pair of tours. The width of
    # each pulse comes from a dimer measurement on an independent copy.
    u = np.arange(t - step / 2, 0, -step)
    z = np.exp(-1j * omega * u)
    clock, samples = [], []
    for epsilon in WIDTH:
        for arm in (z.real, z.imag):
            for side in (1, -1):
                row = []
                for val in side * arm:
                    hits, duration = timer(epsilon * step * abs(val))
                    row.append(int(np.sign(val)) * hits)
                    assert abs(duration - epsilon * step * abs(val)) < 3e-10
                clock.append(row)
                samples.append(epsilon * step * side * arm)
    return np.array(samples), clock


def advance(wave, system, elapsed):
    e, v = system
    return ((wave @ v) * np.exp(-1j * elapsed[:, None] * e)) @ v.T


def measure(records, size, bias, duration, step, omega):
    matrix = np.array(records["shift_energy_and_odd_work_x18"])
    matrix = matrix[abs(matrix[:, 0]) <= size, 1:] / 18
    terms = matrix.reshape(len(matrix), 6, 2)
    diag = {k: terms[:, k + bias + 2, 0] for k in (-1, 0, 1)}
    meter = terms[:, bias + 2, 1]
    systems = {
        k: eigh_tridiagonal(p, -0.5 * np.ones(len(p) - 1)) for k, p in diag.items()
    }
    g = systems[0][1][:, 0]
    initial = (g * g) @ meter
    widths, hands = prepare(duration, step, omega)
    packet = np.tile(g.astype(complex), (len(widths), 1))
    parked = packet.copy()
    for pulse in widths.T:
        width = abs(pulse)
        before = (step - width) / 2
        packet = advance(packet, systems[0], before)
        for side in (1, -1):
            mask = np.sign(pulse) == side
            packet[mask] = advance(packet[mask], systems[side], width[mask])
            parked[mask] *= np.exp(
                -1j
                * (
                    (step - width[mask, None]) * diag[0]
                    + width[mask, None] * diag[side]
                )
            )
        packet = advance(packet, systems[0], before)
    prob = abs(packet) ** 2
    np.testing.assert_allclose(prob.sum(1), 1, rtol=0, atol=1e-10)
    # Same experiment with no writer, and with exchange held but the
    # electric energy, drive and ground preparation unchanged.
    idle = advance(g[None, :], systems[0], np.array([duration]))
    absent = ((abs(idle) ** 2) @ meter)[0]
    stopped = (abs(parked) ** 2) @ meter
    assert abs(initial - absent) < 1e-11
    assert max(abs(stopped - initial)) < 1e-11
    return {
        "bias": bias,
        "duration": duration,
        "spacing": step,
        "spacing_hits": timer(step)[0],
        "command": omega,
        "signed_width_hits": hands,
        "odd": np.rint(WORK * (prob @ meter)).astype(np.int64).tolist(),
        "absent": round(WORK * float(absent)),
        "parked": np.rint(WORK * stopped).astype(np.int64).tolist(),
    }


def collect():
    data = read(48)
    data.update(
        work_divisions=WORK,
        clock_divisions=CLOCK,
        widths=list(WIDTH),
        design_sha256=digest(HERE / "DESIGN.md"),
        measurements=[],
    )
    for bias in (0, 1):
        for t, step in WINDOWS:
            for omega in FREQ:
                small, large = (
                    measure(data, cutoff, bias, t, step, omega) for cutoff in (32, 48)
                )
                assert max(abs(x - y) for x, y in zip(small["odd"], large["odd"])) <= 2
                data["measurements"].append(large)
    return data


def verify(data, previous):
    for a, b in zip(data["measurements"], previous["measurements"], strict=True):
        for key in ("odd", "absent", "parked"):
            np.testing.assert_allclose(a.pop(key), b.pop(key), atol=3, rtol=0)
    assert data == previous


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--write", type=Path)
    args = parser.parse_args()
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    records = collect()
    if args.write:
        with args.write.open("x") as f:
            f.write(json.dumps(records, separators=(",", ":")) + "\n")
    else:
        verify(records, json.loads(OUT.read_bytes()))
        print("Occupied circuits, pulse clocks and second-circuit work verified.")
