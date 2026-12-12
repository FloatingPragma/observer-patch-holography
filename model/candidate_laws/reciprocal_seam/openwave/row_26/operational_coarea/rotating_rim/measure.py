"""Eliminate an unknown common volume from three optical and stock comparisons."""

import argparse
from fractions import Fraction as Q
from hashlib import sha256
import json
from math import isqrt
from pathlib import Path

import sympy as sp
import numpy as np

from ....receipts import matches
from ..consensus_code.instrument import (
    panel as region_energy,
    enroll,
    neighbourhood,
    ordering,
    release,
    require,
    run,
)
from ..consensus_code.measure import measure_code, outside_readers, read_kernel
from ..consensus_code.optics import (
    backgrounds,
    calibrate,
    collider,
    loop,
)
from ..optical_horizon.ring import PATHS, outside, outside_path
from ..optical_horizon.probe import recover, run_probes
from ..optical_horizon.survey import harmonic

HERE = Path(__file__).resolve().parent
PITCH = 10**10


def difference(v):
    return [v[(i + 1) % 3] - v[(i + 2) % 3] for i in range(3)]


def obstruction(singles, doubles):
    """If a common change exists it is parallel to d and this minor vanishes."""
    d = difference([s + 2 * b for s, b in zip(singles, doubles, strict=True)])
    mean = sum(a * b for a, b in zip(d, doubles, strict=True))
    r = [mean + (s - b) * x for x, s, b in zip(d, singles, doubles, strict=True)]
    return d, r, d[0] * r[1] - d[1] * r[0]


def bounds(squares):
    # Each root is within 1/PITCH of its lower approximation. Use a
    # rational polynomial evaluated with a uniform Lipschitz remainder.
    def root(q):
        return Q(isqrt(int(q * PITCH**2)), PITCH)

    small, large = zip(*squares, strict=True)
    s, b = map(lambda w: list(map(root, w)), (small, large))
    eps = Q(1, PITCH)
    require(all(0 < z < 64 for pair in squares for z in pair), "Bad optical area")
    d, r, m = obstruction(s, b)
    # |d| <=24, |delta d| <=6 eps, |r|<=768, |delta r|<=384 eps.
    # Two products in m give |delta m|<=27648 eps.
    low, high = m - 27648 * eps, m + 27648 * eps
    gap = max(y - x for x, y in zip(s, b, strict=True)) + eps
    pil = root(Q(27))
    return dict(
        area_gaps_upper=str(gap),
        pilot_lower=str(pil),
        min_relative_residual=str(1 - gap / pil),
        direction=[str(t) for t in d],
        projected=[str(t) for t in r],
        minor_bounds=[str(low), str(high)],
    )


def single_pulse(chart, Stepper, face, bank, home, k, ring, L):
    # One exterior launch. Require one shared side when available.
    j = min((i for i in ring if L[face, i] < 0), key=lambda i: (-L[face, i], i))
    gain = int(-L[face, j])
    path = outside_path(chart, face, PATHS[home][k], [j])
    counts = run_probes(
        chart, Stepper(chart), [j], [1], np.ones((1, 1), dtype=int), path, bank
    ).tolist()
    (z,) = recover(counts, chart.owners, [1])
    return dict(
        path=PATHS[home][k],
        loop=loop(chart, j),
        counters=counts,
        signal=str(z),
        sides=gain,
    )


def panel(survey, wiring, build, Stepper, kernel):
    home = survey["center"]
    fixed = ordering(wiring, home, 0)
    pilot, scale = calibrate(wiring, home, fixed, build, Stepper)
    records = []
    squares = []
    for k in range(3):
        peers = ordering(wiring, home, k)
        outer = neighbourhood(wiring, home, peers)
        code = measure_code(peers, outer, kernel)
        arms = []
        for i, peer in enumerate(fixed):
            j = peers.index(peer)
            work, odd, field = region_energy(home, peers, outer, j)
            energy = work + odd + field / 18
            letters = code["records"][j]["full_words"]
            chart = build(enroll(wiring, home, peer), observer=home)
            coords, hubs, L = harmonic(chart, home)
            corners = hubs[2:] + hubs[:2]
            bank, _ = backgrounds(chart, home, peers, j)
            require(len(bank) == 2 * letters, "Missing branch")
            # Unchanged six transmissions and the same three receiving paths.
            geometry = survey["panels"][1 + i]
            protocol, counters, (single, rho, forecast) = outside(
                chart, home, coords, corners, Stepper(chart), bank
            )
            require(
                json.loads(json.dumps(protocol)) == survey["unchanged_outside_protocol"]
                and counters == geometry["outside_oriented_counts"],
                "Changed optical response",
            )
            require(single == i and rho == sp.Rational(1, 9), "Missing direction")
            cells = []
            for side, (_, gamma) in enumerate(forecast):
                addr = corners[(single + side) % 3]
                info = next(z for z in geometry["cells"] if z["face"] == addr)
                area2 = sp.Rational(info["chart_area"]) ** 2 / gamma.det()
                require(area2 == sp.Rational(info["area_squared"]), "Missed local area")
                cells.append(Q(area2))
            if k == 0:
                squares.append(cells)
            require(cells == squares[i], "Different angular calibration")
            pulse = single_pulse(
                chart, Stepper, corners[k], bank, home, k, set(coords) - set(corners), L
            )
            units = Q(scale * pulse["sides"], 18) / Q(pulse["signal"])
            require(
                units in (1, 2) and 7**units.numerator == letters,
                "Marked pulse does not predict word count",
            )
            arms.append(
                dict(
                    closed=peer,
                    words=letters,
                    regional_energy=str(energy),
                    backgrounds=len(bank),
                    pulse=pulse,
                    area_units=int(units),
                    optical_square=str(cells[int(i != k)]),
                )
            )
        records.append(dict(order=peers, receivers=code["receivers"], arms=arms))
    proof = bounds(squares)
    require(Q(proof["min_relative_residual"]) > 0, "Not a pilot exclusion")
    if home == 22:
        low, high = map(Q, proof["minor_bounds"])
        require(
            abs(Q(proof["direction"][0])) > Q(6, PITCH), "Indeterminate orientation"
        )
        require(low > 0 or high < 0, "Free-price test inconclusive")
    else:
        require(squares[0] == squares[1] == squares[2], "Broken threefold rotation")
    return dict(
        home=home,
        order=fixed,
        pilot=pilot,
        rows=records,
        squares=[[str(v) for v in pair] for pair in squares],
        certificate=proof,
    )


def experiment(archive=None):
    raw = (HERE.parent / "optical_horizon/readings.json").read_bytes()
    previous = json.loads(raw)
    require(
        previous["manifests"] == {str(i): v for i, v in run.MANIFESTS.items()},
        "Different run",
    )
    kernel = read_kernel()
    build, Stepper, hashes = collider()
    require(hashes == previous["ldc_sha256"], "Collider changed")
    (stock,), _, digest = outside_readers([(4, 7)])
    require(digest == kernel["digest"] and len(set(stock)) == 7, "Bad pilot alphabet")
    panels = []
    for survey in previous["surveys"]:
        wiring, _ = release(survey["level"], survey["center"], archive)
        panels.append(panel(survey, wiring, build, Stepper, kernel))
    return dict(
        release=run.RELEASE,
        manifests=previous["manifests"],
        journals=previous["journals"],
        wasm_sha256=digest,
        ldc_sha256=hashes,
        previous_sha256=sha256(raw).hexdigest(),
        stars=panels,
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--archive", type=Path)
    p.add_argument("--verify", action="store_true")
    args = p.parse_args()
    if not __debug__:
        raise RuntimeError("Replays require assertions.")
    result = json.loads(json.dumps(experiment(args.archive)))
    if args.verify:
        require(matches(HERE / "readings.json", result), "Different volume test")
        print("Both stations and all three rotations verified.")
    else:
        print(json.dumps(result, indent=2))
