"""Predict held angular records from three ports on a level-13 booked clock history."""

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from model.experiments.mamenas_visser_family_measurements.nucleons import (
    measure,
    sphere,
)

HERE = Path(__file__).resolve().parent
SHOTS = 65536
SEED = 731953
ALPHA = 0.01
LABELS = ("plus", "zero", "minus")
# Registered before the two reader banks run. The same three addresses serve both frames.
TRAIN = [0, 1, 4]
SKY = np.array(
    [
        [1, 1, 1],
        [1, 0, 0],
        [0, 1, 1],
        [-1, 2, 3],
        [2, -1, 1],
        [-2, -1, 2],
        [1, 3, -2],
        [2, 1, 4],
    ],
    dtype=float,
)


def unit_rows(points):
    return points / np.linalg.norm(points, axis=1, keepdims=True)


def cubic(cosine):
    return (5 * cosine**3 - 3 * cosine) / 2


def frames():
    return tuple(unit_rows(v) for v in law.port_vectors())


def smooth_axes(directions):
    physical, conjugate = frames()
    return cubic(directions @ physical.T) @ conjugate / 4


def spin_effects(axis):
    zero = np.outer(axis, axis)
    odd = 1j * law.hat(axis)
    return np.stack([(np.eye(3) - zero + odd) / 2, zero, (np.eye(3) - zero - odd) / 2])


def detection(rho, axes):
    """An analyzer of strength w measures spin with probability w and prints zero otherwise."""
    probabilities = []
    for axis in axes:
        strength = np.linalg.norm(axis)
        if strength > 1 + 1e-12:
            raise ValueError("Angular analyzer outside the effect interval")
        if strength < 1e-14:
            probabilities.append([0.0, 1.0, 0.0])
            continue
        effects = spin_effects(axis / strength)
        row = min(1.0, strength) * np.einsum("aij,ji->a", effects, rho).real
        row[1] += 1 - min(1.0, strength)
        row = np.maximum(row, 0.0)
        probabilities.append(row / sum(row))
    return np.array(probabilities)


def quadratic_chart(points):
    x, y, z = points.T
    return np.column_stack([x * x, y * y, z * z, x * y, y * z, z * x])


def site_history(archive, port):
    word = sphere.first_word(archive)
    sector = word[port]
    incident = []
    turn = np.eye(3)
    for tick, (a, b, edge, sign) in enumerate(sphere.steps(archive)):
        if port not in (a, b):
            continue
        fired = sign == -1  # The archived aa and bb comparison stocks are pure.
        incident.append([tick, list(edge), sign])
        turn = measure.turns(edge, fired)[sector] @ turn
    return sector, turn, incident


def analyze(counts, frame, offgrid, physical, radius):
    readings = np.asarray(counts, dtype=float) / SHOTS
    signed = readings[:, 0] - readings[:, 2]
    # The inversion uses only the three registered readings, with no source key.
    design = np.vstack([frame, offgrid])
    interpolation = np.linalg.solve(frame[TRAIN].T, design.T).T
    difference = np.abs(interpolation @ signed[TRAIN] - signed)
    bounds = (1 + np.abs(interpolation).sum(axis=1)) * radius
    held = [i for i in range(len(frame)) if i not in TRAIN]
    projected = physical @ (physical.T @ signed[:12] / 4)
    residual = np.sqrt(np.mean((signed[:12] - projected) ** 2))
    return {
        "held_ports": len(held),
        "held_sky_directions": len(offgrid),
        "held_port_max_abs_error": float(max(difference[held])),
        "held_sky_max_abs_error": float(max(difference[12:])),
        "held_max_fraction_of_simultaneous_bound": float(
            max(
                difference[held + list(range(12, len(design)))]
                / bounds[held + list(range(12, len(design)))]
            )
        ),
        "closest_physical_dipole_rms": float(residual),
        "closest_physical_dipole_lower_rms": float(max(0.0, residual - radius)),
        "largest_signed_port": float(max(abs(signed[:12]))),
        "zero_probability_range_at_ports": [
            float(min(readings[:12, 1])),
            float(max(readings[:12, 1])),
        ],
    }


def run():
    archive = json.loads(sphere.EXCERPT.read_bytes())
    physical, conjugate = frames()
    sky = unit_rows(SKY)
    even = quadratic_chart(physical)

    def fit(a):
        return int(np.linalg.matrix_rank(a, tol=1e-10))

    kernel = cubic(physical @ physical.T)
    geometry = {
        "frames": [physical.tolist(), conjugate.tolist()],
        "fit_addresses": TRAIN,
        "held_sky_unit_directions": sky.tolist(),
        "gram_identity_max_error": float(np.max(abs(kernel - conjugate @ conjugate.T))),
        "dipole_cubic_inner_product_max_error": float(
            np.max(abs(physical.T @ conjugate))
        ),
        "odd_dipole_rank": fit(physical),
        "sampled_angular_cubic_rank": fit(kernel),
        "even_quadratic_ranks": [fit(even), fit(quadratic_chart(conjugate))],
        "even_cross_chart_reconstruction_error": float(
            np.max(
                abs(
                    even
                    @ np.linalg.lstsq(even, quadratic_chart(conjugate), rcond=None)[0]
                    - quadratic_chart(conjugate)
                )
            )
        ),
        "unobserved_cubic_dimension": 7 - fit(kernel),
        "invisible_xyz_max_at_ports": float(np.max(abs(np.prod(physical, axis=1)))),
        "invisible_xyz_at_111_over_sqrt3": float(np.prod(sky[0])),
        "offgrid_cubic_analyzer_strengths": np.linalg.norm(
            smooth_axes(sky), axis=1
        ).tolist(),
    }
    # One expectation of a signed [-1,1] outcome for every direction, bank, launch and sector.
    comparisons = 20 * 2 * 2 * 2
    radius = float(np.sqrt(2 * np.log(2 * comparisons / ALPHA) / SHOTS))
    seeds = np.random.SeedSequence(SEED).spawn(2)
    banks = [np.random.default_rng(seed) for seed in seeds]
    launches = {
        "archived_aligned": np.diag([1.0, 0.0, 0.0]),
        "circular_challenge": spin_effects(unit_rows(np.array([[2.0, -1.0, 3.0]]))[0])[
            0
        ],
    }
    sites = []
    for port in (3, 1):
        sector, turn, history = site_history(archive, port)
        frame = (physical, conjugate)[sector]
        offgrid = sky if sector == 0 else smooth_axes(sky)
        axes = np.vstack([frame, offgrid])
        panels = {}
        for label, launch in launches.items():
            rho = turn @ launch @ turn.conj().T
            p = detection(rho, axes)
            rows = []
            for rng in banks:
                counts = [rng.multinomial(SHOTS, row).tolist() for row in p]
                rows.append(
                    {
                        "counts": counts,
                        "analysis": analyze(counts, frame, offgrid, physical, radius),
                    }
                )
            panels[label] = rows
        sites.append(
            {
                "port": port,
                "sector": sector,
                "incident_tape": history,
                "nonzero_bookings": sum(sign == -1 for _, _, sign in history),
                "launches": panels,
            }
        )
    return {
        "schema": "oph.mv.wired-angular-readout.v1",
        "shots_per_setting": SHOTS,
        "seed": SEED,
        "outcomes": LABELS,
        "familywise_error_probability": ALPHA,
        "signed_means_tested": comparisons,
        "signed_mean_simultaneous_radius": radius,
        "archive_sha256": hashlib.sha256(sphere.EXCERPT.read_bytes()).hexdigest(),
        "level": archive["level"],
        "cell": archive["cell"],
        "geometry": geometry,
        "sites": sites,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    group = parser.add_mutually_exclusive_group()
    group.add_argument("--write", action="store_true")
    group.add_argument("--check", action="store_true")
    args = parser.parse_args()
    target = HERE / "results.json"
    encoded = json.dumps(run(), indent=2, allow_nan=False) + "\n"
    if args.check:
        if target.read_text() != encoded:
            raise SystemExit("Angular receiver counts or calibration differ")
        print("Angular receiver counts and held tests reproduced.")
    else:
        target.write_text(encoded)


if __name__ == "__main__":
    main()
