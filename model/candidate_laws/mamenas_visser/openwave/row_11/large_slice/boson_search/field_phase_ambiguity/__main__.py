"""Test transverse field ambiguity of the ordinary optical archive."""

import argparse
from collections import deque
from hashlib import sha256
from itertools import combinations
import json
from math import sqrt
from pathlib import Path

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from model.executable_model.carrier import cell
from model.experiments.mamenas_visser_formation import dynamic_slice as sim
from .....row_20.comparison_green.instrument import lean_labels
from ...lepton_search.dressed_flux.__main__ import geometry
from .. import photon_routes_held as held
from .. import photon_routes_replay as routes
from ..closed_return.__main__ import ARCHIVE, enroll


OUT = Path(__file__).with_name("receipt.json")
STEP = 1 / 4
OWNER = 7961447
PORT = 10
LAGS = 20
TOL = 3e-12


def face_distance(curl, start):
    """Graph distance on faces sharing a seam."""
    linked = (abs(curl) @ abs(curl).T) == 1
    distances = {start: 0}
    queue = deque([start])
    while queue:
        i = queue.popleft()
        for j in np.flatnonzero(linked[i]):
            if j not in distances:
                distances[j] = distances[i] + 1
                queue.append(j)
    assert len(distances) == len(curl)
    farthest = max(distances.values())
    return min(i for i, d in distances.items() if d == farthest), farthest


def field_controls():
    boundary, curl, _ = geometry(lean_labels(cell()))
    faces = [f for f in combinations(range(12), 3)
             if all(seam in law.LABELLING for seam in combinations(f, 2))]
    source = next(i for i, face in enumerate(faces) if PORT in face)
    receiver, distance = face_distance(curl, source)

    # Independently set the transverse electric initial field on a face
    # boundary. No charge or current is subsequently supplied.
    a = np.zeros((LAGS + 2, 30))
    a[1] = -STEP * curl[source]
    for i in range(LAGS):
        a[i+2] = 2*a[i+1] - a[i] - STEP**2 * (curl.T @ (curl @ a[i+1]))
    b = a @ curl.T
    e = -np.diff(a, axis=0) / STEP
    np.testing.assert_allclose(e @ boundary.T, 0, atol=TOL, rtol=0)
    np.testing.assert_allclose(np.diff(b, axis=0), -STEP * (e @ curl.T), atol=TOL, rtol=0)
    np.testing.assert_allclose(np.diff(e, axis=0), STEP * (b[1:-1] @ curl), atol=TOL, rtol=0)
    energy = (np.einsum("ij,ij->i", e, e) + np.einsum("ij,ij->i", b[:-1], b[1:])) / 2
    np.testing.assert_allclose(energy, 1.5, atol=TOL, rtol=0)
    far_energy = .5 * b[:-1, receiver] * b[1:, receiver]
    mean_e_curl = .5 * ((e[:-1] + e[1:]) @ curl[receiver])
    np.testing.assert_allclose(np.diff(far_energy), -STEP * b[1:-1, receiver] * mean_e_curl,
                               atol=TOL, rtol=0)
    assert STEP**2 * np.linalg.eigvalsh(curl @ curl.T)[-1] < 4
    assert np.count_nonzero(b[:distance, receiver]) == 0
    assert abs(b[distance, receiver]) > TOL
    return a, {"source_face": list(faces[source]), "receiver_face": list(faces[receiver]),
               "shared_seam_distance": distance, "model_step": STEP,
               "positive_arm_receiver_face_phase_by_step": np.round(b[:, receiver], 12).tolist(),
               "positive_arm_receiver_electric_curl_by_step": np.round(e @ curl[receiver], 12).tolist(),
               "first_nonzero_receiver_face_phase_step": distance,
               "initial_staggered_energy_vacuum_plus_minus": [0, 1.5, 1.5],
               "max_abs_energy_error_plus_arm": round(float(np.max(abs(energy-1.5))), 14),
               "positive_arm_receiver_face_staggered_energy_by_step": np.round(far_energy, 12).tolist()}


def optical_comparison(topology, source, potential, face):
    """Reconstruct original and parked rows, then test the phase-only coupling."""
    owners = topology["enrolled_owners"]
    links = topology["enrolled_links"]
    owner = next(i for i, o in enumerate(owners) if o["row"] == OWNER)
    sectors = (np.asarray([o["sector_word"] for o in owners])[:, None] >> np.arange(12)) & 1
    incident = [i for i, (a, b, *_) in enumerate(links) if owner in (a, b)]
    seam = tuple(sorted((PORT, min(set(face) - {PORT}))))
    tap = law.LABELLING.index(seam)
    kick = potential[1:LAGS+1, tap]
    phase_ends = np.zeros((LAGS, 12))
    phase_ends[:, seam[0]] = kick
    phase_ends[:, seam[1]] = -kick
    # Constant scalar phases commute all the intervening local turns. Their
    # signed sums are the phases at the terminal/shared comparisons.
    phase_ends = np.cumsum(phase_ends, axis=0)
    bank = json.loads(held.DESIGN.read_bytes())
    starts = tuple(s-1 for s in bank["held_parked_sweeps"])
    errors = np.zeros(2)
    observed = 0

    def compare(**entry):
        nonlocal observed
        phase = phase_ends[entry["lag"]]
        for key, odds in (("native_material", "probabilities"),
                          ("parked_material", "parked_probabilities")):
            material = entry[key]
            for orientation in (1, -1):
                perturbed = material.astype(complex)
                perturbed[owner] *= np.exp(1j * orientation * phase)[:, None]
                errors[0] = max(errors[0], np.max(abs(abs(perturbed)**2 - material**2)))
                for i in incident:
                    a, b, _, _, p, q, active = links[i]
                    x, y = perturbed[a, p], perturbed[b, q]
                    # Common gateway turns act on both endpoints with one
                    # calibrated sector block. They preserve the overlap of
                    # equal sectors and leave orthogonal sectors orthogonal.
                    if active:
                        count = int(entry["native" if key == "native_material" else "parked"][i]).bit_count()
                        turn = sim.rotation(p, q, count)
                        sa, sb = 3*sectors[a, p], 3*sectors[b, q]
                        x = turn[sa:sa+3, sa:sa+3].conj().T @ x
                        y = turn[sb:sb+3, sb:sb+3].conj().T @ y
                    p_minus = (1 - (sectors[a, p] == sectors[b, q]) * abs(np.vdot(x, y))**2) / 2
                    errors[1] = max(errors[1], abs(p_minus-entry[odds][i]))
        observed += 1

    result = routes.run(starts, topology=topology, source=source, record_booking=compare)
    assert observed == len(starts)*LAGS
    assert max(errors) < TOL
    return {"owner_row": OWNER, "owner_port": PORT, "held_replay_appointments": observed,
            "incident_connections_replayed": len(incident),
            "baseline_archive_sweeps": result["baseline_archive_sweeps"],
            "original_optical_sign_bits_verified": result["original_distinct_comparison_bits_checked"],
            "original_optical_terminal_bits_verified": result["original_terminal_bits_checked"],
            "phase_tap_seam": list(seam),
            "largest_per_booking_phase_at_endpoint": round(float(np.max(abs(kick))), 12),
            "largest_terminal_intensity_difference_and_sign_probability_difference": np.round(errors, 14).tolist()}


def field_receiver(fields):
    b = np.asarray(fields["positive_arm_receiver_face_phase_by_step"])
    arms = np.stack((np.zeros(LAGS+1), b[:LAGS+1], -b[:LAGS+1]))
    probabilities = (1+np.stack((np.cos(arms), np.sin(arms)), axis=-1)) / 2
    n = 2**19
    counts = np.array([np.random.default_rng(seed).binomial(n, probabilities)
                       for seed in (7961447, 7961449)])
    radius = sqrt(np.log(2 * counts.size / .01) / (2*n))
    assert np.max(abs(counts/n-probabilities)) < radius
    p, m = counts[:, 1, :, 1]/n, counts[:, 2, :, 1]/n
    resolved = np.flatnonzero((p-.5 > radius).all(axis=0) & (m-.5 < -radius).all(axis=0)
                              | (p-.5 < -radius).all(axis=0) & (m-.5 > radius).all(axis=0))
    assert resolved.size > 0
    return {"shots_per_setting": n, "simultaneous_99_probability_halfwidth": round(radius, 12),
            "counts_by_station_vacuum_plus_minus_step_X_Y": counts.tolist(),
            "both_signed_field_arms_resolved_at_receiver_steps": resolved.tolist()}


def run():
    topology, source, *_ = enroll()
    potential, fields = field_controls()
    optical = optical_comparison(topology, source, potential, fields["source_face"])
    return {"archived_return_source_sha256": sha256(ARCHIVE.read_bytes()).hexdigest(),
            "optical_records": optical, "field_controls": fields, "field_receiver": field_receiver(fields)}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    data = run()
    if args.write:
        OUT.write_text(json.dumps(data, indent=2) + "\n")
    elif data != json.loads(OUT.read_text()):
        raise SystemExit("Optical field ambiguity differs from the saved observer records")
    print(data["optical_records"], data["field_receiver"]["both_signed_field_arms_resolved_at_receiver_steps"])


if __name__ == "__main__":
    main()
