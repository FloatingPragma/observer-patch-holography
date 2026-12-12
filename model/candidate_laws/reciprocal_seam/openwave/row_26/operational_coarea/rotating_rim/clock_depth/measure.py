"""Three sharp stationary clocks compare two signed light arrivals on the 22 masks."""

import argparse
from hashlib import sha256
import json
from math import pi
from pathlib import Path
from types import SimpleNamespace

import numpy as np

from .....row_27.pentagon_light.proper_frequency.measure import (
    BUDGET,
    N,
    fringe,
    gap,
    observe,
)
from .....row_27.pentagon_light.return_clock.path import Modes
from ...consensus_code.instrument import enroll, release
from ...consensus_code.optics import collider, loop
from ..local_calibration.calibrate import read

HERE = Path(__file__).resolve().parent
SEED = 22092328
SEND = 24
# The six outer contacts on the three corners opposite 9, 23 and 28.
MOUNTS = ((29, (21, 31)), (2, (14, 17)), (8, (11, 20)))
PULSE = 10**10


def quotient(x, y):
    assert 0 < y[0] <= y[1] and 0 < x[0] <= x[1]
    return [float(x[0] / y[1]), float(x[1] / y[0])]


def observe_duration(counts, static):
    x = 2 * np.array(counts) / N - 1
    y = x[..., 0] + 1j * x[..., 1]
    radius = 2 * np.sqrt(np.log(2 * BUDGET / 0.01) / N) + 2e-10
    assert np.min(abs(y)) > radius
    z = y[:, 0] * y[:, 1] * np.conj(y[:, 2] * y[:, 3])
    interval = np.angle(z[0] * z[1].conj()) / 4
    error = np.arcsin(radius / abs(y)).sum() / 4
    # The charge changes by one third; the two static readings have half-bin error.
    scale = abs(sum(static))
    assert interval * sum(static) > 0 and scale > 1
    delta = [abs(interval) - error, abs(interval) + error]
    return quotient(delta, [(scale - 1) / 1e9, (scale + 1) / 1e9])


def marks(ch, step, sender, faces):
    """Use a blank, the first pulse alone, and both, at each monitored face."""
    electric = np.zeros((ch.S, 3))
    magnetic = np.zeros((ch.F, 3))
    source = ch.C[:, sender].toarray()
    events = {f: [] for f in faces}
    for n in range(SEND + 16):
        if n == 0:
            electric[:, 1:] += source
        if n == SEND:
            electric[:, 2:] -= source
        step.step(electric, magnetic)
        for f, times in events.items():
            i = len(times)
            if i < 2:
                contrast = int(np.diff(np.rint(magnetic[f, i : i + 2] * PULSE))[0]) * (
                    1 - 2 * i
                )
                if abs(contrast) > 1000:
                    assert contrast > 0
                    times.append([n + 1, contrast])
    for (a, x), (b, y) in events.values():
        assert b - a == SEND and abs(x - y) <= 2
    return events


def panel(ch, step, arm, sender_loop, rng):
    # No detector is mounted on any of the three disconnected owners.
    ix = np.flatnonzero(ch.member)
    remap = {int(a): i for i, a in enumerate(ix)}
    assert set(ch.seam_a) | set(ch.seam_b) == set(ix)
    active = SimpleNamespace(
        owners=len(ix),
        area=ch.area,
        C=ch.C,
        S=ch.S,
        seam_a=np.searchsorted(ix, ch.seam_a),
        seam_b=np.searchsorted(ix, ch.seam_b),
    )
    det = SimpleNamespace(
        ch=active,
        idx={
            (int(a), int(b)): i
            for i, (a, b) in enumerate(zip(active.seam_a, active.seam_b, strict=True))
        },
    )
    modes = Modes(det)
    (sender,) = [f for f in range(ch.F) if loop(ch, f) == sender_loop]
    faces = []
    for a, ports in MOUNTS:
        (f,) = [
            int(f)
            for f in set(ch.face[66:69])
            if all(
                (min(a, b), max(a, b)) in {(x, y) for x, y, _ in loop(ch, f)}
                for b in ports
            )
        ]
        faces.append(f)
    assert faces.count(faces[arm]) == 1 and len(set(faces)) == 2
    events = marks(ch, step, sender, sorted(set(faces)))
    # A unit circulation is an electric displacement. Its normal mode
    # strengths include the measured transmitter's c2 mass.
    kick = (ch.C.T @ ch.C[:, sender]).toarray().ravel() @ modes.faces / modes.factor
    rows = []
    for (a, edges), f in zip(MOUNTS, faces, strict=True):
        t = np.array([n for n, _ in events[f]])
        times = np.arange(t[-1] + 1)
        arg = times[:, None] * modes.theta
        wave = (
            -np.sin(arg) * kick
            + np.sin(np.maximum(times - SEND, 0)[:, None] * modes.theta) * kick
        )
        for b in edges:
            # Neutral assembly. Three distinct colours, one negative stock at 22.
            others = [u for u, _ in MOUNTS if u != a]
            owners = [remap[i] for i in [a, b, 22, *others]]
            rate, d, meter = gap(det, modes, owners, [1, 4, 5, 2, 3])
            assert 0 < abs(rate) * t[-1] < pi / 4
            z = fringe(-rate, d, np.cos(arg), np.sin(arg), wave)
            phase, err, k = observe(z[t], rng)
            assert np.all(abs(phase + t * rate) < err)
            elapsed = observe_duration(k, meter)
            assert elapsed[0] < SEND / 108 < elapsed[1]
            rows.append(
                dict(
                    edge=[a, b],
                    face=f,
                    static=meter,
                    counts=k.tolist(),
                    signed_phase=round(float(phase[0] - phase[1]), 9),
                    normalized=elapsed,
                )
            )
    ratios = []
    for j in range(3):
        if j != arm:
            for s in range(2):
                ratios.append(
                    quotient(
                        rows[2 * j + s]["normalized"], rows[2 * arm + s]["normalized"]
                    )
                )
    return dict(marks=events, clocks=rows, joined_single=ratios)


def run():
    raw = (HERE.parent / "readings.json").read_bytes()
    source = json.loads(raw)
    star = next(r for r in source["stars"] if r["home"] == 22)
    pilot = tuple(map(tuple, star["pilot"]["launch"]))
    wiring, _ = release(2, 22)
    build, stepper, hashes = collider()
    assert hashes == source["ldc_sha256"] and star["order"] == [9, 23, 28]
    _, a, m = read()[22]
    rng = np.random.default_rng(SEED)
    panels = []
    for i, closed in enumerate(star["order"]):
        c = build(enroll(wiring, 22, closed), observer=22)
        p = panel(c, stepper(c), i, pilot, rng)
        assert m[i, i] == 1 and m[(i + 1) % 3, i] == 2
        squared = 4 * a[i, i] / a[(i + 1) % 3, i]
        predictions = [float(squared**power) for power in (0.5, 0.25)]
        for low, high in p["joined_single"]:
            assert low < 1 < high
            assert all(q < low or q > high for q in predictions)
        panels.append(dict(closed=closed, sheet_layer=predictions, **p))
    assert 3 * 6 * 2 * 8 < BUDGET
    return dict(
        release=source["release"],
        manifest=source["manifests"]["2"],
        journal=source["journals"]["2"],
        rim=sha256(raw).hexdigest(),
        ldc=hashes,
        seed=SEED,
        clock_trials=N,
        pilot=pilot,
        panels=panels,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError("Enable assertions")
    text = json.dumps(run(), indent=1, allow_nan=False) + "\n"
    if args.verify:
        assert (HERE / "readings.json").read_text() == text
        print("Verified all 18 clock comparisons.")
    else:
        print(text, end="")
