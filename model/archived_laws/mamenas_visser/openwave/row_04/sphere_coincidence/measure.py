"""Native sign and two optical reads on the same original sphere material."""

import argparse
import gzip
import json
from pathlib import Path

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from model.candidate_laws.mamenas_visser.openwave.row_03.weighed_return import (
    instrument as clock,
)
from model.candidate_laws.mamenas_visser.openwave.row_04.orbital_line.acquire import (
    MATCH,
    spectrum,
)

HERE = Path(__file__).resolve().parent
STOPS = (0, 1, 2, 4, 8, 16, 32, 64, 127, 128, 256, 509, 512, 1024)
CONTROL_STOPS = (0, 64, 256, 1024)
SEEDS = (473047, 473059)
SHOTS = 2**20
READY = 1 - 137 / 65536


def encoded(value):
    return (
        json.dumps(value, sort_keys=True, separators=(",", ":"), allow_nan=False) + "\n"
    ).encode()


def probabilities(delayed, reference, overlap, first):
    """Axes are comparison (+,−,not offered), then each optical label (0,1,timeout)."""
    weights = np.zeros((3, 3, 3))
    if delayed == reference:
        orders = [(delayed, reference, 1.0)]
        negative = (1 - min(1.0, max(0.0, overlap))) / 2
    else:
        orders = [(delayed, reference, 0.5), (reference, delayed, 0.5)]
        negative = 0.5
    if first:
        # Pump first only on a matched material pair. Both identical pumps overwrite its timing.
        assert delayed == reference
        negative = 0.0
    for a, b, weight in orders:
        for i, wa in ((a, READY), (2, 1 - READY)):
            for j, wb in ((b, READY), (2, 1 - READY)):
                if first and 2 in (i, j):
                    weights[2, i, j] += weight * wa * wb
                else:
                    weights[0, i, j] += weight * wa * wb * (1 - negative)
                    weights[1, i, j] += weight * wa * wb * negative
    return weights.ravel()


def full_sign_check(s, b, v, u):
    """Independent literal signed projectors and the candidate feedback on two six-level inputs."""
    left = np.zeros(6)
    right = np.zeros(6)
    left[3 * s : 3 * s + 3], right[3 * b : 3 * b + 3] = v, u
    incoming = np.outer(left, right)
    result = np.zeros((2, 2, 2))
    for sign, direction in enumerate((1, -1)):
        branch = (incoming + direction * incoming.T) / 2
        # Both self stocks on this preparation have positive SWAP with certainty.
        operators = law.seam_kraus(MATCH[0], law.CONTRAST_RANGE[sign])
        for p, left_op in enumerate(operators):
            for q, right_op in enumerate(operators):
                after = left_op @ branch @ right_op.T
                result[sign, p, q] = np.vdot(after, after).real
    outcome = probabilities(s, b, float((u @ v) ** 2), False).reshape(3, 3, 3)
    np.testing.assert_allclose(
        result, outcome[:2, :2, :2] / READY**2, rtol=0, atol=3e-13
    )


def acquire(long=False):
    archive = json.loads(gzip.decompress((HERE / "formation.json.gz").read_bytes()))
    _, optics, _, _ = clock.loaded_source()
    standards = json.loads(
        (HERE.parents[1] / "row_02/rest_clock_closure/results.json").read_bytes()
    )
    ranges = {}
    for station in standards["labs"]:
        for row in station["sources"]:
            key = str(row["port"])
            ranges.setdefault(key, []).append(row["optical_interval"])
    # Read out through the native three-turn spectrometer, on a full matching and its reversal.
    for edge in MATCH:
        for booking in (edge, edge[::-1]):
            np.testing.assert_allclose(
                spectrum(booking)["native"], [0, 1], rtol=0, atol=2e-13
            )
    seeds = (473063, 473069) if long else SEEDS
    stops = (2047, 2048, 4093, 4096, 8191, 8192, 16381, 16384) if long else STOPS
    controls = () if long else CONTROL_STOPS
    rngs = [np.random.default_rng(seed) for seed in seeds]
    panels = {}
    for level, region in archive["levels"].items():
        for cell in region["cells"]:
            tape = clock.rest.sphere.steps(cell)
            sectors = clock.rest.sphere.first_word(cell)
            raw = []
            updates = []
            for p, b in enumerate(sectors):
                f, _ = clock.rest.material(tape, p, b, np.sqrt(2.0))
                u, _ = clock.rest.material(tape, p, b, optics["contrast"])
                raw.append(f[:, 0].real)
                updates.append(u.real)
            for p, (v, u) in enumerate(zip(raw, updates, strict=True)):
                s = sectors[p]
                shifted = (p + 1) % 12
                key = f"{level}/{cell['cell']}/{p}"
                banks = {}
                for k in stops:
                    live = np.linalg.matrix_power(u, k) @ v
                    for case in (
                        ("native", "idle", "pump_first", "shifted_reference")
                        if k in controls
                        else ("native",)
                    ):
                        donor = shifted if case == "shifted_reference" else p
                        current = v if case == "idle" else live
                        overlap = float((current @ raw[donor]) ** 2)
                        if k == 64 and case in ("native", "shifted_reference"):
                            full_sign_check(s, sectors[donor], current, raw[donor])
                        pr = probabilities(
                            s, sectors[donor], overlap, case == "pump_first"
                        )
                        banks[f"{case}/{k}"] = [
                            rng.multinomial(SHOTS, pr).tolist() for rng in rngs
                        ]
                panels[key] = banks
    return {
        "schema": "mv.sphere_joint.v1",
        "seeds": seeds,
        "shots": SHOTS,
        "stops": stops,
        "control_stops": controls,
        "range_radians_per_radar_trip": ranges,
        "weak_contrast": optics["contrast"],
        "words_per_radar_trip": clock.MESH,
        "panels": panels,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    parser.add_argument("--long", action="store_true")
    args = parser.parse_args()
    raw = encoded(acquire(long=args.long))
    dest = HERE / ("long_counts.json.gz" if args.long else "counts.json.gz")
    if args.write:
        dest.write_bytes(gzip.compress(raw, mtime=0))
    elif gzip.decompress(dest.read_bytes()) != raw:
        raise ValueError("Sphere comparison differs from the recorded original starts")
    print(
        "Reproduced joint SWAP/optical counts at both stations across twelve ports on every enrolled cell."
    )


if __name__ == "__main__":
    main()
