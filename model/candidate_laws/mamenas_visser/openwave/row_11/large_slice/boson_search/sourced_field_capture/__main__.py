"""Compare two closed transverse sources with a local passive field load."""

import argparse
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from model.executable_model.carrier import cell
from .....row_20.comparison_green.instrument import lean_labels
from ...lepton_search.dressed_flux.__main__ import geometry
from .. import photon_routes_held as held
from .. import photon_routes_replay as routes
from ..closed_return.__main__ import ARCHIVE, calibrate_marked, enroll
from ..field_phase_ambiguity.__main__ import LAGS, STEP, face_distance


RECEIPT = Path(__file__).with_name("receipt.json")
TOL = 3e-12
LOAD_STEP = 11
FACES = tuple(face for face in combinations(range(12), 3)
              if all(edge in law.LABELLING for edge in combinations(face, 2)))


def field_read(boundary, curl, drive, pickup, source_amplitude, arrival):
    """Read independent signed store amplitudes and the staggered field work."""
    seam_count = boundary.shape[1]
    potential = np.zeros((LAGS + 2, seam_count))
    far_flux = np.zeros(LAGS + 1)
    field_energy = np.zeros(LAGS + 1)
    source_out, pickup_out = source_amplitude, 0.
    work = np.zeros(LAGS + 1)
    pickup_midpoints = np.zeros(LAGS + 1)
    for step in range(1, LAGS + 1):
        old, here = potential[step-1:step+1]
        magnetic = curl @ here
        old_electric = (old-here)/STEP
        free_electric = old_electric + STEP*(curl.T @ magnetic)
        free_mid = (old_electric+free_electric)/2
        far_flux[step] = pickup @ here
        pickup_midpoints[step] = pickup @ free_mid
        current = np.zeros(seam_count)
        if step == 1 or step == arrival:
            mode, before = (drive, source_amplitude) if step == 1 else (pickup, 0.)
            # The local quarter-turn rotates the field's midpoint channel
            # and the separately initialized source or receiver store.
            field_in = mode @ free_mid
            field_out, store_out = before, -field_in
            current = (field_in-field_out)*mode/STEP
            if step == 1:
                source_out = store_out
            else:
                pickup_out = store_out
        electric = free_electric - STEP*current
        potential[step+1] = here - STEP*electric
        next_magnetic = curl @ potential[step+1]
        np.testing.assert_allclose(boundary @ current, 0, atol=TOL, rtol=0)
        np.testing.assert_allclose(boundary @ electric, 0, atol=TOL, rtol=0)
        np.testing.assert_allclose(next_magnetic-magnetic, -STEP*(curl @ electric), atol=TOL, rtol=0)
        field_energy[step] = (electric @ electric + magnetic @ next_magnetic)/2
        work[step] = -STEP*(current @ (old_electric+electric))/2
    np.testing.assert_allclose(np.diff(field_energy), work[1:], atol=TOL, rtol=0)
    source_debit = (source_amplitude**2-source_out**2)/2
    receiver_credit = pickup_out**2/2
    np.testing.assert_allclose(work[1], source_debit, atol=TOL, rtol=0)
    if arrival is not None:
        np.testing.assert_allclose(work[arrival], -receiver_credit, atol=TOL, rtol=0)
    np.testing.assert_allclose(field_energy[-1]+receiver_credit, source_debit, atol=TOL, rtol=0)
    reached = np.flatnonzero(abs(far_flux) > TOL)
    return potential, {
        "source_store_amplitudes_before_after": [source_amplitude, source_out],
        "receiver_store_amplitudes_before_after": [0., pickup_out],
        "source_store_debit": source_debit,
        "receiver_store_credit": receiver_credit,
        "receiver_signed_face_flux_at_load": None if arrival is None else float(far_flux[arrival]),
        "receiver_incident_electric_midpoint_at_load": None if arrival is None else float(pickup_midpoints[arrival]),
        "first_resolved_signed_face_flux_step": None if reached.size == 0 else int(reached[0]),
        "staggered_field_energy_at_end": float(field_energy[-1]),
        "field_work_at_source": float(work[1]),
        "field_work_at_receiver": None if arrival is None else float(work[arrival]),
    }


def field_test(boundary, curl, port):
    """Keep the receiver fixed while changing the geometry of the source current."""
    source = next(i for i, face in enumerate(FACES) if port in face)
    tap = tuple(sorted((port, min(set(FACES[source]) - {port}))))
    seam = law.LABELLING.index(tap)
    adjacent = next(i for i, row in enumerate(curl) if i != source and row[seam])
    receiver, distance = face_distance(curl, source)
    pickup = curl[receiver] / np.linalg.norm(curl[receiver])
    reference = curl[source]
    # Orient the neighboring circulation so the two currents reinforce on
    # their shared seam. This keeps the same tap and changes the multipole.
    pair = reference + np.sign(reference[seam]*curl[adjacent, seam])*curl[adjacent]
    projected = []
    shapes = {}
    for label, shape in (("one_face", reference), ("two_faces", pair)):
        drive = shape / np.linalg.norm(shape)
        reads = {}
        for name, amplitude, booking in (
            ("source_on", 1., LOAD_STEP), ("reverse_source", -1., LOAD_STEP),
            ("vacuum", 0., LOAD_STEP), ("parked_load", 1., None),
            ("early_load", 1., 2),
        ):
            potential, readings = field_read(boundary, curl, drive, pickup, amplitude, booking)
            reads[name] = readings
            if name == "source_on":
                projected.append(potential[1:LAGS+1, seam])
        signal, reverse = reads["source_on"], reads["reverse_source"]
        assert signal["receiver_store_credit"] > TOL
        assert reads["vacuum"]["receiver_store_credit"] == 0
        assert reads["vacuum"]["source_store_debit"] == 0
        assert reads["parked_load"]["receiver_store_credit"] == 0
        assert reads["early_load"]["receiver_store_credit"] == 0
        np.testing.assert_allclose(signal["receiver_store_credit"],
                                   reverse["receiver_store_credit"], atol=TOL, rtol=0)
        np.testing.assert_allclose(signal["receiver_store_amplitudes_before_after"][1],
                                   -reverse["receiver_store_amplitudes_before_after"][1], atol=TOL, rtol=0)
        np.testing.assert_allclose(signal["receiver_signed_face_flux_at_load"],
                                   -reverse["receiver_signed_face_flux_at_load"], atol=TOL, rtol=0)
        shapes[label] = reads
    assert abs(shapes["one_face"]["source_on"]["receiver_store_credit"]
               - shapes["two_faces"]["source_on"]["receiver_store_credit"]) > TOL
    return projected, {"port": port, "tap": list(tap), "face": list(FACES[source]),
                       "adjacent_face": list(FACES[adjacent]), "receiver_face": list(FACES[receiver]),
                       "receiver_face_distance_from_source": distance, "forms": shapes}


def shared_optical_comparison(topology, original, checks):
    """Try the new fields as phase-only attachments to the original material."""
    owners = topology["enrolled_owners"]
    links = topology["enrolled_links"]
    sectors = (np.asarray([o["sector_word"] for o in owners])[:, None] >> np.arange(12)) & 1
    starts = tuple(s-1 for s in json.loads(held.DESIGN.read_text())["held_parked_sweeps"])
    callbacks, peak_delta = 0, 0.

    def compare(**booking):
        nonlocal callbacks, peak_delta
        lag = booking["lag"]
        for owner, tap, pulses in checks:
            for pulse in pulses:
                for phase in (pulse[lag], -pulse[lag]):
                    factors = np.ones(12, dtype=complex)
                    factors[tap] = np.exp(1j*np.asarray([phase, -phase]))
                    for values, table in (("native_material", "probabilities"),
                                          ("parked_material", "parked_probabilities")):
                        preparation = booking[values]
                        read = preparation[owner] * factors[:, None]
                        peak_delta = max(peak_delta, float(abs(abs(read)**2-preparation[owner]**2).max()))
                        for index, (a, b, _, _, p, q, _) in enumerate(links):
                            if owner in (a, b):
                                x = read[p] if a == owner else preparation[a, p]
                                y = read[q] if b == owner else preparation[b, q]
                                # A common turn preserves same-sector overlaps.
                                prob = (1-(sectors[a, p] == sectors[b, q])*abs(np.vdot(x, y))**2)/2
                                peak_delta = max(peak_delta, abs(prob-booking[table][index]))
        callbacks += 1

    result = routes.run(starts, topology=topology, source=original, record_booking=compare)
    assert callbacks == len(starts)*LAGS and peak_delta < TOL
    return {"held_appointments": callbacks,
            "verified_comparison_bits": result["original_distinct_comparison_bits_checked"],
            "verified_terminal_bits": result["original_terminal_bits_checked"],
            "largest_change_in_original_optical_law": round(float(peak_delta), 14),
            "largest_accumulated_tap_phase_model_radians": round(
                max(float(abs(pulse).max()) for _, _, pulses in checks for pulse in pulses), 14)}


def run():
    topology, original, cycle, _, sectors, _ = enroll()
    a, b, _, _, p, q, active = topology["enrolled_links"][cycle[2]]
    assert active and sectors[2] == (1, 1)
    boundary, curl, _ = geometry(lean_labels(cell()))
    courant = STEP**2 * (3 + np.sqrt(5))
    assert courant < 4
    rows, checks = [], []
    for owner, port in ((a, p), (b, q)):
        endpoint = topology["enrolled_owners"][owner]
        _, clock = calibrate_marked(endpoint)
        pulses, field = field_test(boundary, curl, port)
        rows.append({"row": endpoint["row"], "archived_material_clock": clock, "field_control": field})
        checks.append((owner, field["tap"], [np.cumsum(pulse) for pulse in pulses]))
    return {"source_range_manifest_sha256": sha256(ARCHIVE.read_bytes()).hexdigest(),
            "field_step_model_units": STEP, "load_step": LOAD_STEP,
            "courant_value": round(float(courant), 12), "endpoints": rows,
            "optical": shared_optical_comparison(topology, original, checks)}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = json.loads(json.dumps(run(), default=float, allow_nan=False), parse_float=lambda x: round(float(x), 13))
    if args.write:
        RECEIPT.write_text(json.dumps(result, indent=2) + "\n")
    elif result != json.loads(RECEIPT.read_text()):
        raise SystemExit("Sourced field transfer differs from the saved observer records")
    for row in result["endpoints"]:
        print(row["row"], {name: arms["source_on"]["receiver_store_credit"]
                           for name, arms in row["field_control"]["forms"].items()})
    print(result["optical"])


if __name__ == "__main__":
    main()
