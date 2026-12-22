"""Recover two port rulers from observer rotation counts on held X owners."""

import argparse
from hashlib import sha256
import json
from math import ceil, floor
from pathlib import Path

import numpy as np

from .....observer_atlas.smart_batch.records import counts, radius
from .....row_03.clock_standard.__main__ import SHOTS, joint_law, matrix_from_counts
from ..persistent_x_loop.__main__ import archive_panels, lab
from ..x_kinetic_range.__main__ import plain


OUT = Path(__file__).with_name("receipt.json")
EARLIER = Path(__file__).parent.parent / "x_extended_rod" / "receipt.json"
BOOT_DATES = (1, 2, 1000)
SEEDS = (111271, 111289)
HOLD = (10, 11)
SITES = ((8, 9), (8, 10), (8, 11))
TOL = 2e-11


def available_settings():
    source = json.loads(lab.RECEIPT.read_bytes())["capture"]
    records = [np.frombuffer(bytes.fromhex(source[f"sign{day}"]), "u1").reshape(2, 33)[:, :30]
               for day in BOOT_DATES]
    menus = [dict() for _ in lab.law.LABELLING]
    at_home = [set() for _ in lab.law.LABELLING]
    for day, owner_banks in zip(BOOT_DATES, records, strict=True):
        for owner, tape in zip(lab.ROWS, owner_banks, strict=True):
            for index, byte in enumerate(tape):
                negatives = int(byte).bit_count()
                label = min(4, negatives)
                if label > 0:
                    menus[index].setdefault(label, (day, owner, int(byte)))
                    if owner == lab.ROWS[0]:
                        at_home[index].add(label)
    return menus, at_home


def from_rotation(matrix, error):
    """Turn a signed rotation interval into a bound on its angle-axis vector."""
    sine = (matrix - matrix.T)[[2, 0, 1], [1, 2, 0]] / 2
    magnitude = np.linalg.norm(sine)
    cosine = (np.trace(matrix) - 1) / 2
    sine_error = error / np.sqrt(2)
    polar_error = np.sqrt(1.25) * error / np.hypot(magnitude, cosine)
    assert magnitude > sine_error and polar_error < 1 and cosine > 0
    angle = np.arctan2(magnitude, cosine)
    angle_error = np.arcsin(polar_error)
    vector_error = angle_error + (angle + angle_error) * 2 * sine_error / magnitude
    return angle * sine / magnitude, float(vector_error)


def measure_turn(rng, pair, enrollment, sector):
    day, owner, byte = enrollment
    band = slice(3 * sector, 3 * sector + 3)
    rotation = lab.sim.rotation(*pair, byte.bit_count())[band, band]
    law = joint_law(rotation)
    bank = np.array([[counts(rng, item, SHOTS) for item in axis] for axis in law])
    measured = matrix_from_counts(bank)
    # Nine signed product means use a width of two. The spin decoder
    # multiplies each mean by 3/2, yielding this Frobenius allowance.
    vector, error = from_rotation(measured, 9 * radius(SHOTS))
    exact, _ = from_rotation(rotation.real, 0)
    assert np.linalg.norm(vector - exact) <= error
    return vector, error, exact, {
        "sweep": day, "owner": owner, "posted_byte": f"{byte:02x}",
        "radians": vector, "radius": error, "joint_spin_counts": bank,
    }


def infer_seam(rng, pair, menu, sector):
    low, high = min(menu), max(menu)
    s, t = np.sqrt(np.array([low, high]) / 2)
    (x, ex, a, rows), (y, ey, b, other) = [measure_turn(rng, pair, menu[k], sector) for k in (low, high)]
    lo, hi = t / (s * (t - s)), -s / (t * (t - s))
    return lo*x + hi*y, lo*ex - hi*ey, lo*a + hi*b, [rows, other]


def separation(points, errors, pair):
    a, b = pair
    return float(np.linalg.norm(points[b] - points[a])), float(errors[a] + errors[b])


def relative_separation(points, errors, pair):
    length, error = separation(points, errors, pair)
    reference, allowance = separation(points, errors, SITES[0])
    assert reference > allowance
    scale = 10**11
    low = floor(scale * max(0, length - error) / (reference + allowance)) / scale
    high = ceil(scale * (length + error) / (reference - allowance)) / scale
    return [low, high]


def held_forecast(rng, points, errors, exact_points, menu, sector):
    a, b = HOLD
    k = 2 / lab.law.THETA
    p, q = points[a], points[b]
    row = []
    for label, enrollment in sorted(menu.items()):
        s = np.sqrt(label / 2)
        measured, read_error, exact, records = measure_turn(rng, HOLD, enrollment, sector)
        prediction = s * (p + q) - k * s**2 * np.cross(p, q)
        exact_prediction = s * (exact_points[a] + exact_points[b]) - k * s**2 * np.cross(
            exact_points[a], exact_points[b])
        np.testing.assert_allclose(exact_prediction, exact, atol=TOL, rtol=0)
        ep, eq = errors[a], errors[b]
        uncertainty = s * (ep + eq) + k * s**2 * (np.linalg.norm(p)*eq + np.linalg.norm(q)*ep + ep*eq)
        residual = float(np.linalg.norm(measured - prediction))
        assert residual <= uncertainty + read_error
        row.append({"observed": records, "forecast": prediction, "forecast_radius": uncertainty,
                    "forecast_to_observed_difference": residual})
    return row


def fit_station(seed, menus, training, decoder):
    rng = np.random.default_rng(seed)
    results = []
    for sector in (0, 1):
        collected = [infer_seam(rng, lab.law.LABELLING[index], menus[index], sector) for index in training]
        sums, radii, exact, records = zip(*collected, strict=True)
        points = decoder @ np.array(sums)
        errors = abs(decoder) @ radii
        exact_points = decoder @ np.array(exact)
        np.testing.assert_array_less(np.linalg.norm(points - exact_points, axis=1), errors)
        distances = {}
        for pair in SITES[1:]:
            band = relative_separation(points, errors, pair)
            length, _ = separation(exact_points, errors, pair)
            ref, _ = separation(exact_points, errors, SITES[0])
            assert band[0] < length/ref < band[1]
            distances[f"{pair[0]}-{pair[1]}"] = band
        held = held_forecast(rng, points, errors, exact_points, menus[lab.law.LABELLING.index(HOLD)], sector)
        results.append({"training_count_records_by_seam": dict(zip(map(str, training), records, strict=True)),
                        "inferred_centers": points, "center_radii": errors,
                        "distance_in_8_9_side_units": distances, "held_terminal_contact": held})
    clear, marked = results
    for edge in clear["distance_in_8_9_side_units"]:
        assert clear["distance_in_8_9_side_units"][edge][0] > marked["distance_in_8_9_side_units"][edge][1]
    return {"seed": seed, "clear": clear, "marked": marked}


def previous_arrivals(archive):
    prior = EARLIER.read_bytes()
    catalog = json.loads(prior)
    assert catalog["archive"] == archive
    records = []
    for route in catalog["sweep_one_X_controls"]:
        assert route["path"][0] == 8 and route["path"][-2:] == [10, 11]
        assert route["booked_contact_clear_and_marked_rung_work"] == [0, 0]
        mass = sum(rate for port, _, rate in route["retained_terminal_port_sign_word_and_probability"] if port == 11)
        assert mass == 1 / 8
        records.append({"path": route["path"], "X_arrival_probability": mass,
                        "signed_seam_and_work_ledger": route["field_on_each_retained_arrival"],
                        "local_clear_and_marked_rung_work": [0, 0]})
    return sha256(prior).hexdigest(), records


def run():
    _, archive = archive_panels()
    menus, at_home = available_settings()
    incidence = np.array([np.eye(12)[a] + np.eye(12)[b] for a, b in lab.law.LABELLING])
    exclude = lab.law.LABELLING.index(HOLD)
    training = [i for i, menu in enumerate(menus) if i != exclude and len(menu) > 1]
    native_only = [i for i in training if len(at_home[i]) > 1]
    assert np.linalg.matrix_rank(incidence[native_only]) == 11
    assert np.flatnonzero(~incidence[native_only].any(axis=0)).tolist() == [11]
    design = incidence[training]
    assert np.linalg.matrix_rank(design) == 12
    decoder = np.linalg.pinv(design)
    np.testing.assert_allclose(decoder @ design, np.eye(12), atol=TOL, rtol=0)
    digest, arrivals = previous_arrivals(archive)
    return plain({
        "archive": archive, "extended_X_receipt_sha256": digest,
        "actual_earlier_X_route_and_work_records": arrivals,
        "port_pairs": SITES, "held_seam": HOLD, "training_seam_indices": training, "spin_offers_per_axis_pair": SHOTS,
        "X_owner_only_rank": 11, "X_owner_only_unmeasured_port": 11, "joint_training_rank": 12,
        "stations": [fit_station(seed, menus, training, decoder) for seed in SEEDS],
    })


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    result = run()
    if parser.parse_args().write:
        OUT.write_text(json.dumps(result, separators=(",", ":"), allow_nan=False) + "\n")
    elif json.loads(OUT.read_text()) != result:
        raise SystemExit("Held X orbital rulers differ from the receipt")
    print("Verified independent held orbital ruler counts, terminal forecast and range incompatibility.")


if __name__ == "__main__":
    main()
