"""Acquire and check unrelayed arrivals from an independently surveyed fan."""

import argparse
from hashlib import sha256
from io import BytesIO
import json
from math import sqrt
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

import numpy as np

from ....row_26.vacuum_release.sphere import Survey
from ..atlas import charts
from ..detector import Detector
from ..geodesic.instrument import instrument
from ..geodesic.measure import calibration
from .reader import UNIT, STOP, clock, read, smooth

HERE = Path(__file__).resolve().parent
R = 144
SEED = 2712026


def build(temp, magnetic):
    # Repeat with the direct magnetic recurrence as a roundoff check.
    exe = Path(temp) / "fan"
    opts = ["-DMAGNETIC"] if magnetic else []
    subprocess.run(
        [
            "c++",
            "-std=c++17",
            "-O3",
            "-Wall",
            "-Wextra",
            "-Werror",
            *opts,
            str(HERE / "fan.cpp"),
            "-o",
            str(exe),
        ],
        check=True,
    )
    return exe


def run(exe, m, r, b, n):
    raw = subprocess.check_output([str(exe), str(m), str(r), str(b), str(n)])
    data = np.loadtxt(BytesIO(raw))
    assert data.shape == (n, 7 * (m - 4))
    return np.stack(np.split(data, m - 4, axis=1))


def native_check(exe):
    # The two exact fans of radius 8 are surveyed on the enrolled sphere.
    s = Survey(4)
    det = Detector(s)
    previous = calibration(det)
    reports = []
    for mapping in charts(s):
        m = len(mapping[1])
        for r, b in ((3, 1), (4, 1)):
            n = 2 * (9 - r) - 2
            station = mapping[r][b]
            _, _, v = instrument(det, station)
            E = v[:, None].copy().astype(float)
            B = np.zeros((det.ch.F, 1))
            targets = []
            for sector in range(2, m - 2):

                def face(x, y):
                    return mapping[x + y][(sector * (x + y) + y) % (m * (x + y))]

                x, y = b, r - b
                ports = [
                    face(x + i, y + j)
                    for i, j in [
                        (0, 0),
                        (1, 0),
                        (0, 1),
                        (-1, 1),
                        (-1, 0),
                        (0, -1),
                        (1, -1),
                    ]
                ]
                targets.append([det.faces[o] for o in ports])
            bank = []
            for _ in range(n):
                det.step.step(E, B)
                bank.append(B[targets, 0])
            actual = np.stack(bank, axis=1)
            expected = run(exe, m, r, b, n)
            error = float(np.max(np.abs(expected - actual)))
            assert np.max(abs(actual)) > 1e-10 and error < 1e-13
            reports.append(
                dict(sectors=m, source=station, ports=targets, n=n, max_error=error)
            )
    return dict(earlier=previous, controls=reports)


def case(raw, b):
    p, f, g = raw
    result = read(p, [f, g])
    arm = result["arm"]
    # Independently drop the template. Measure the part of the neighbour
    # signal odd under reflection in the axis of the prompt ordinary image.
    # In local port order those axes are bearings 0 and -30 degrees.
    mirror = (np.array([2, 1, 0, 5, 4, 3]) - arm) % 6

    def odd(data):
        z = smooth(data)[:, 1:]
        return np.max(abs(z - z[:, mirror]), axis=1)

    flat = [f, g][arm]
    other = [f, g][1 - arm]
    assert read(flat, [f, g])["second"] is None
    blank = float(np.max(odd(flat)))
    assert blank < 1e-9
    excess = odd(p)
    ref = odd(other)

    def when(x):
        return int(np.where(x > 1e-5)[0][0] + 1)

    result["reflection"] = dict(
        control_max=blank,
        crossing=when(excess),
        other_crossing=when(ref),
        peak=float(np.max(excess)),
    )
    result["clock"] = clock(result, np.random.default_rng(SEED + b))
    delay = sqrt(6) * (2 * R - b - sqrt(3) * R)
    assert arm == int(delay > 0)
    assert abs(result["turn"] - np.sign(delay) * 30) < 2
    assert all(abs(x - abs(delay)) < 2 for x in result["clock"]["radians"])
    return dict(
        b=b, sender=[R, b], receiver=[R, 3 * R - b], plus_minus_delay=delay, **result
    )


def measure():
    with TemporaryDirectory() as temp:
        exe = build(temp, False)
        cal = native_check(exe)
        data = {}

        def acquire(b):
            return np.vstack([run(exe, m, R, b, STOP) for m in (5, 6)])

        for b in (24, 48):
            data[b] = acquire(b)
        exe = build(temp, True)
        errors = {b: float(np.max(abs(acquire(b) - x))) for b, x in data.items()}
    assert max(errors.values()) < 1e-12
    banks = {str(b): np.rint(x * UNIT).astype(np.int64) for b, x in data.items()}
    cases = [case(banks[str(b)], b) for b in data]
    return dict(
        calibration=cal,
        r=R,
        seed=SEED,
        unit=UNIT,
        steps=STOP,
        design=sha256((HERE / "DESIGN.md").read_bytes()).hexdigest(),
        magnetic_crosscheck=errors,
        cases=cases,
    ), banks


if __name__ == "__main__":
    args = argparse.ArgumentParser(description=__doc__)
    args.add_argument("--verify", action="store_true")
    result, arrays = measure()
    target = HERE / "readings.json"
    data = HERE / "ports.npz"
    if args.parse_args().verify:
        archive = np.load(data)
        assert all(np.array_equal(v, archive[k]) for k, v in arrays.items())
        assert json.loads(target.read_text()) == json.loads(json.dumps(result))
    else:
        target.write_text(json.dumps(result, indent=2) + "\n")
        np.savez_compressed(data, **arrays)
    for c in result["cases"]:
        print(c["b"], c["turn"], c["clock"]["radians"], c["reflection"])
