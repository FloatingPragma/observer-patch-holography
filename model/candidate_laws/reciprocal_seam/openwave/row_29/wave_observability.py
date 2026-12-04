"""Exact reconstruction of free field histories from local signed seam readings."""

import argparse
from collections import defaultdict
from fractions import Fraction
from hashlib import sha256
import json
from math import gcd
from pathlib import Path

import numpy as np
from sympy import Matrix
from sympy.polys.matrices import DomainMatrix

from ...electric import ElectricField
from ..receipts import matches
from ..row_04.phase_domain import APERTURE_SHA256, require
from .camera_pulse import load_chart, signed_incidence
from .finite_pulse import STEP, sides


OUT = Path(__file__).with_name("wave-observability.json")
RECEIVERS = (19, 30, 86)
PRIME = 10007
# Three enclosed ten-seam routes on the enrolled camera. Their stationary parts
# give independent changes of reference at the three private receiver seams.
REFERENCE_LOOPS = (
    (1557806868, 1557806871, 1557806869, 1557806902, 1557806903, 1557806900,
     1557806888, 1557807076, 1557807096, 1557807048),
    (1557804391, 1557804389, 1557804410, 1557804413, 1557804415, 1557804414,
     1557804409, 1557804411, 1557804408, 1557804388),
    (1557806521, 1557806526, 1557806527, 1557806524, 1557806518, 1557806519,
     1557806517, 1557806525, 1557806522, 1557806523),
)


def component_gram(faces, launch):
    """Return canonical face IDs and their signed boundary Gram matrix."""
    gram = np.zeros((len(faces), len(faces)), dtype=np.int64)
    incidence = signed_incidence(faces)
    for incident in incidence.values():
        require(len(incident) <= 2, "More than two faces share a receiver seam")
        for i, x in incident:
            for j, y in incident:
                gram[i, j] += x * y
    # Trace the actual shared seams, including a possible cancellation in the Gram.
    adjacent = defaultdict(set)
    for incident in incidence.values():
        if len(incident) == 2:
            (i, _), (j, _) = incident
            adjacent[i].add(j)
            adjacent[j].add(i)
    reached = {launch}
    opened = [launch]
    while opened:
        new = adjacent[opened.pop()] - reached
        reached.update(new)
        opened.extend(new)
    ids = tuple(sorted(reached))
    # Cx=0 fixes x=0 on any private rim edge and propagates this along each shared seam.
    require(any(len(v) == 1 and v[0][0] in reached for v in incidence.values()),
            "Component lacks a boundary witness for independent face columns")
    return ids, gram[np.ix_(ids, ids)]


def private_seam(faces, face_id):
    """Select the least undirected private seam, then orient it along its face."""
    incidence = signed_incidence(faces)
    return min(((a, b) for a, b in sides(faces[face_id])
                if len(incidence[tuple(sorted((a, b)))]) == 1), key=lambda e: tuple(sorted(e)))


def compact_modes(gram, ids, incidence):
    """Certify disjoint electric and magnetic supports of three blind initial fields."""
    modes = []
    used_seams = set()
    for eigenvalue in (6, 7, 8):
        shifted = gram - eigenvalue * np.eye(len(gram), dtype=np.int64)
        basis = DomainMatrix.from_Matrix(Matrix(shifted)).nullspace().to_Matrix()
        require(basis.rows == 1, "The compact eigenvector must be unique up to scale")
        vector = [int(x) for x in basis]
        scale = gcd(*vector) * (1 if next(x for x in vector if x) > 0 else -1)
        vector = np.array([x // scale for x in vector], dtype=np.int64)
        require(not np.any(shifted @ vector), "Invalid integer eigenvector")
        faces = {i: int(x) for i, x in zip(ids, vector, strict=True) if x}
        edges = {edge for edge, incident in incidence.items()
                 if sum(sign * faces.get(i, 0) for i, sign in incident)}
        # For E0=Cv and B0=0 every later E is proportional to Cv and B to v.
        require(edges and not used_seams.intersection(edges), "Blind preparations share a seam")
        used_seams.update(edges)
        modes.append({"eigenvalue": eigenvalue, "face_amplitudes": [[i, x] for i, x in faces.items()],
                      "nonzero_electric_seams": len(edges)})
    return modes


def extend_row_basis(pivots, row):
    """Add an independent row over GF(10007); a nonzero minor certifies rational rank."""
    while np.any(row):
        col = int(np.flatnonzero(row)[0])
        if col not in pivots:
            pivots[col] = row * pow(int(row[col]), -1, PRIME) % PRIME
            return
        row = (row - row[col] * pivots[col]) % PRIME


def certify_array(gram, sensor_indices, upper):
    """Observe B1 onward from [B0,B1], once with known B0=0 and once unrestricted."""
    n = len(gram)
    sensors = np.eye(n, dtype=np.int64)[list(sensor_indices)]
    left, right = np.zeros_like(sensors), sensors
    step_squared = STEP**2
    h2 = step_squared.numerator * pow(step_squared.denominator, -1, PRIME)
    transfer = (2 * np.eye(n, dtype=np.int64) - h2 * gram) % PRIME
    full, launch = {}, {}
    launch_at = full_at = None
    for tick in range(1, 2 * n + 1):
        for a, b in zip(left, right, strict=True):
            if full_at is None:
                extend_row_basis(full, np.concatenate((a, b)))
            if launch_at is None:
                extend_row_basis(launch, b)
        if launch_at is None and len(launch) == upper:
            launch_at = tick
        if full_at is None and len(full) == 2 * upper:
            full_at = tick
        if launch_at is not None and full_at is not None:
            return {"zero_initial_magnetic": {"rank": len(launch), "sufficient_steps": launch_at},
                    "arbitrary_free_phase": {"rank": len(full), "sufficient_steps": full_at}}
        # Right-multiply the receiver rows by the actual second-order field transfer.
        left, right = (-right) % PRIME, (left + right @ transfer) % PRIME
    raise ValueError("The modular lower bound did not meet the exact blind-mode upper bound")


def reference_windows(gram, sensors):
    """Keep the known-reference electric readings at wait zero as well as later differences."""
    n = len(gram)
    electric = np.eye(n, dtype=np.int64)[list(sensors)]
    magnetic = np.zeros_like(electric)
    h = STEP.numerator * pow(STEP.denominator, -1, PRIME) % PRIME
    launch, general = {}, {}
    first = {}
    for tick in range(2 * n):
        for e, b in zip(electric, magnetic, strict=True):
            extend_row_basis(launch, e)
            extend_row_basis(general, np.concatenate((e, b)))
        for name, pivots, dimension in (("zero_initial_magnetic", launch, n),
                                        ("arbitrary_free_phase", general, 2 * n)):
            if len(pivots) == dimension:
                first.setdefault(name, tick)
        if len(first) == 2:
            return first
        # A row reads e*x_t + b*B_t with active E_t=Cx_t.
        magnetic = (magnetic + h * electric) % PRIME
        electric = (electric - h * (magnetic @ gram)) % PRIME
    raise ValueError("The absolute receiver words do not resolve the entire active field")


def stationary_reference(edges, faces, heads):
    """Construct a source-free static field with independently assignable offsets at all heads."""
    positions = {e: k for k, e in enumerate(edges)}

    def boundaries(rings):
        columns = np.zeros((len(edges), len(rings)), dtype=np.int64)
        for j, ring in enumerate(rings):
            require(len(set(ring)) == len(ring), "The stationary reference needs simple loops")
            for a, b in sides(ring):
                columns[positions[min(a, b), max(a, b)], j] = 1 if a < b else -1
        return columns

    # Subtract each loop's projection onto the full enrolled face span. Both terms
    # have zero divergence; the difference is orthogonal to every open face.
    c, loops = boundaries(faces), boundaries(REFERENCE_LOOPS)
    gram = DomainMatrix.from_Matrix(Matrix(c.T @ c))
    solution, denominator = gram.solve_den(DomainMatrix.from_Matrix(Matrix(c.T @ loops)), method="rref")
    static = int(denominator) * loops.astype(object) - c @ np.array(solution.to_Matrix().tolist(), dtype=object)
    require(not np.any(c.T @ static), "Reference carries a changing face current")
    readings = Matrix([list(static[positions[min(a, b), max(a, b)]] * (1 if a < b else -1))
                       for a, b in heads])
    require(readings.det() != 0, "The three same-charge stationary offsets are dependent")
    # Use one known combination with readily distinguishable signed seam readings.
    mix = readings.inv() * Matrix([3, -6, 9])
    factors = np.array([Fraction(int(x.p), int(x.q)) for x in mix], dtype=object)
    values = static @ factors
    return {edge: v for edge, v in zip(edges, values, strict=True) if v}


def orbit_rank(gram, source_index, upper):
    """The one-launch orbit lies in the span of K^j e_source."""
    row = np.eye(len(gram), dtype=np.int64)[source_index]
    pivots = {}
    for _ in range(len(gram)):
        extend_row_basis(pivots, row)
        row = row @ gram % PRIME
    require(len(pivots) == upper, "The named launch did not span the predicted dimension")
    return len(pivots)


def scaled_magnetic(gram, weights, steps):
    """Yield the exact integers 9^(t-1) B_t for a sharp launch E0=3 C w and B0=0."""
    previous = np.zeros(len(gram), dtype=object)
    current = -(gram @ np.array(weights, dtype=object))
    stencil = 18 * np.eye(len(gram), dtype=np.int64) - gram
    for _ in range(steps):
        yield current
        previous, current = current, stencil @ current - 81 * previous


def decode_weights(gram, sensors, samples, initial=None):
    """Decode bounded signed loop weights from the actual three local time series only."""
    n = len(gram)
    stencil = 18 * np.eye(n, dtype=np.int64) - gram
    current = -gram[list(sensors), :]
    previous = np.zeros_like(current)
    equations = []
    if initial is not None:
        require(len(initial) == len(sensors), "Incomplete reference-subtracted initial seam reading")
        # At time zero a private seam sees 3*w_i electric thirds relative to the reference.
        at_zero = 3 * np.eye(n, dtype=np.int64)[list(sensors)]
        equations.append(np.column_stack((at_zero, [v % PRIME for v in initial])))
    for readings in samples:
        require(len(readings) == len(sensors), "Incomplete simultaneous receiver reading")
        equations.append(np.column_stack((current, [v % PRIME for v in readings])))
        previous, current = current, (current @ stencil - 81 * previous) % PRIME
    require(sum(len(block) for block in equations) >= n, "Too few readings to recover the launch")
    system = np.vstack(equations) % PRIME
    for col in range(n):
        positions = np.flatnonzero(system[col:, col])
        require(len(positions) > 0, "Receiver records do not determine every weight")
        pivot = col + int(positions[0])
        system[[col, pivot]] = system[[pivot, col]]
        normalized = system[col] * pow(int(system[col, col]), -1, PRIME) % PRIME
        system = (system - system[:, col, None] * normalized) % PRIME
        system[col] = normalized
    require(not np.any(system[n:, -1]), "Inconsistent receiver records")
    weights = [(int(x) + PRIME // 2) % PRIME - PRIME // 2 for x in system[:n, -1]]
    if initial is not None:
        require([3 * weights[i] for i in sensors] == list(initial), "Bounded weights fail the initial seam words")
    for forecast, observed in zip(scaled_magnetic(gram, weights, len(samples)), samples, strict=True):
        require([int(forecast[i]) for i in sensors] == list(observed),
                "Bounded weights fail the exact receiver readings")
    return weights


def decode_experiment(ids, gram, faces, edges):
    """Decode a sharp synthesized electric field, then open the held seam histories."""
    sensors = [ids.index(i) for i in RECEIVERS]
    # Source preparation. Each weight adds an oriented whole-unit electric loop.
    weights = [int.from_bytes(sha256(("loop weight " + str(i)).encode()).digest()[:8], "big") % PRIME
               - PRIME // 2 for i in ids]
    weights[:3] = [-(PRIME // 2), 0, PRIME // 2]
    selected = [faces[i] for i in ids]
    incidence = signed_incidence(selected)
    seams = sorted(incidence)
    initial = {edge: 3 * sum(sign * weights[j] for j, sign in columns) for edge, columns in incidence.items()}
    heads = [private_seam(faces, i) for i in RECEIVERS]
    reference = stationary_reference(edges, faces, heads)
    parked = ElectricField(edges, reference, faces=faces)
    launched = {e: initial.get(e, 0) + reference.get(e, 0) for e in edges}
    field = ElectricField(edges, launched, faces=faces)
    require(not any(parked.divergence().values()), "The stationary reference has unbalanced charge")
    require(not any(field.divergence().values()), "The test launch must be charge-free")
    baseline = [parked.read(*e) for e in heads]
    raw = [field.read(*e) for e in heads]
    relative = [v - base for v, base in zip(raw, baseline, strict=True)]
    require(baseline == [3, -6, 9] and all(x.denominator == 1 for x in relative),
            "The prepared reference does not match the three receiver offsets")
    parked.step(STEP)
    require(all(parked.read(*e) == reference.get(e, 0) for e in edges), "The parked reference moved")
    training = []
    for step in range(1, 36):
        prior = [field.read(*seam) for seam in heads]
        field.step(STEP)
        readings = [(field.read(*e) - value) * 9**(step - 1) / STEP
                    for e, value in zip(heads, prior, strict=True)]
        require(all(value.denominator == 1 for value in readings), "Unexpected electric reading scale")
        training.append(list(map(int, readings)))

    recovered = decode_weights(gram, sensors, training)
    referenced = decode_weights(gram, sensors, training[:-1], list(map(int, relative)))
    require(recovered == referenced == weights, "The signed launch reconstruction differs from its preparation")
    head_edges = {tuple(sorted(h)) for h in heads}
    reserved = [e for e in seams if e not in head_edges]
    # Predict the future electric increments on every reserved seam without opening them.
    held = []
    for tick, prediction in enumerate(scaled_magnetic(gram, recovered, 40), start=1):
        if tick <= len(training):
            continue
        expected = [sum(sign * prediction[i] for i, sign in incidence[e]) for e in reserved]
        previous = [field.read(*edge) for edge in reserved]
        field.step(STEP)
        measured = [(field.read(*e) - v) * 9**(tick - 1) / STEP
                    for e, v in zip(reserved, previous, strict=True)]
        require(measured == expected, "The reconstructed launch failed an independent seam forecast")
        held.append({"step": tick, "nonzero": sum(bool(x) for x in expected),
                     "first_seam_scaled_reading": int(expected[0]),
                     "all_scaled_readings_sha256": sha256(json.dumps(expected, separators=(",", ":")).encode()).hexdigest()})
    return {"preparation": "sharp zero-divergence E0=reference+3 C w, B0=0; bounded signed integer loop coefficients",
            "initial_seam_comparison": {"reference_loop_routes": [list(r) for r in REFERENCE_LOOPS], "stationary_offset_rank": 3,
                                        "parked": list(map(int, baseline)), "launched": list(map(int, raw)),
                                        "known_reference_decoding_updates": len(training) - 1},
            "weight_range": [-(PRIME // 2), PRIME // 2], "receiver_faces": list(RECEIVERS),
            "scaled_reading": "9^(t-1) times the signed seam increment divided by h",
            "training_steps": [1, len(training)], "training_readings": training,
            "recovered_weights_in_component_order": recovered, "held_seams": len(reserved),
            "first_held_seam": list(reserved[0]), "held": held}


def result():
    _, edges, faces, launch = load_chart()
    ids, gram = component_gram(faces, launch)
    modes = compact_modes(gram, ids, signed_incidence(faces))
    supports = [{i for i, _ in m["face_amplitudes"]} for m in modes]
    require(tuple(min(s) for s in supports) == RECEIVERS, "Receiver choices differ from calibration")
    locations = [(ids[0],), RECEIVERS[:1], RECEIVERS[:2], RECEIVERS]
    arrays = []
    for sensors in locations:
        blind = [m["eigenvalue"] for m, s in zip(modes, supports, strict=True) if s.isdisjoint(sensors)]
        bounds = certify_array(gram, [ids.index(i) for i in sensors], len(ids) - len(blind))
        arrays.append({"receiver_faces": list(sensors),
                       "oriented_private_seams": [list(private_seam(faces, i)) for i in sensors],
                       "blind_eigenvalues": blind, **bounds})
    reference = reference_windows(gram, [ids.index(i) for i in RECEIVERS])
    # This many three-head snapshots leave a nonzero vector in the rational
    # nullspace. With x_q=0, x_(q+j)=-x_(q-j) by the reversible second-order
    # recurrence. An arbitrary x_(q-1) determines both sides, including x_0
    # and x_1, which determine a realizable B_0 since the step is nonzero.
    # Only the heads at times 0..q-1 constrain the 103 coordinates of x_(q-1).
    q = (len(ids) - 1) // len(RECEIVERS)
    require(reference == {"zero_initial_magnetic": q, "arbitrary_free_phase": 2 * q + 1},
            "Known-reference sufficient windows differ from the rational lower bounds")
    return {"aperture_sha256": APERTURE_SHA256, "source_face": launch, "component_faces": list(ids),
            "field_step": str(STEP), "rank_certificate_prime": PRIME,
            "observable": "signed electric change on one private seam per receiver, divided by the field step",
            "compact_modes": modes, "arrays": arrays,
            "known_reference_updates_with_launch_read": reference,
            "known_reference_shorter_windows": {
                "zero_initial_magnetic": {"updates": q - 1, "scalar_readings_including_launch": q * len(RECEIVERS),
                                         "unknowns": len(ids)},
                "arbitrary_free_phase": {"updates": 2 * q, "zero_midpoint_step": q,
                                        "earlier_scalar_readings": q * len(RECEIVERS),
                                        "unknowns_at_preceding_step": len(ids)}},
            "three_receiver_shorter_windows": {
                "zero_initial_magnetic": {"steps": 34, "scalar_readings": 102, "unknowns": len(ids)},
                "arbitrary_free_phase": {"steps": 69, "zero_midpoint_step": 35, "earlier_scalar_readings": 102,
                                         "unknowns_at_preceding_step": len(ids)}},
            "named_launch_spatial_orbit_rank": orbit_rank(gram, ids.index(launch),
                                                         len(ids) - sum(launch not in s for s in supports)),
            "sharp_field_decoding": decode_experiment(ids, gram, faces, edges)}


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    data = result()
    if args.verify:
        require(matches(OUT, data), "Different camera reconstruction certificate")
        print("Verified the compact blind fields and exact reach of all four receiver arrays.")
    else:
        print(json.dumps(data, indent=2))
