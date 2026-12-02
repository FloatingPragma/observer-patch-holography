"""Compare both ranged upper arrivals on one signed clock at each common pickup."""

import argparse
import gzip
from hashlib import sha256
import json
from math import log
from pathlib import Path

import numpy as np

from .....row_29.emission_reception.measure import TOL
from .....row_29.emitted_plane.measure import chord_in_receiver_frame
from .. import photon_routes_held as held
from .. import photon_routes_replay as replay
from ..closed_return.__main__ import enroll
from ..cold_optical_carrier_phase.__main__ import OUT as CARRIER
from ..cold_optical_carrier_phase.__main__ import scalar_carrier
from ..ranged_optical_steps.__main__ import certify_positive_words, extended_paths
from ..retained_optical_arrival.__main__ import apparatus
from ..vertex_or_transient.__main__ import verify


OUT = Path(__file__).with_name("receipt.json.gz")
STARTS = 2**35
SEEDS = (390361, 390367)
FAMILY = 4096


def flag_coherence(material, calibrator, turn):
    """Compare the arrived material's turn with an independent local reference turn."""
    held_reference = np.kron(material, turn @ calibrator)
    turned_receiver = np.kron(turn @ material, calibrator)
    return complex(np.vdot(held_reference, turned_receiver))


def phase_bank(material, calibrator, turn, received, prepared, rng):
    coherence = flag_coherence(material, calibrator, turn)
    np.testing.assert_allclose(abs(coherence), 1, atol=TOL, rtol=0)
    plus = np.clip((1 + np.array([coherence.real, coherence.imag]))/2, 0, 1)
    heralds = rng.binomial(STARTS, prepared, size=(2, len(prepared)))
    counts = np.array([
        rng.multinomial(n, [p*received, (1-p)*received, 1-received])
        for n, p in zip(heralds.sum(axis=1), plus, strict=True)
    ])
    total = counts[:, :2].sum(axis=1)
    observed = (counts[:, 0] - counts[:, 1])/total
    width = np.sqrt(2*log(2*FAMILY/.01)/total)
    np.testing.assert_array_less(abs(observed - 2*plus + 1), width)
    tone = complex(*observed)
    angle = float(np.angle(tone))
    radius = float(np.arcsin(np.linalg.norm(width)/abs(tone)))
    assert abs(np.angle(tone/coherence)) < radius
    return {
        "preparation_counts_by_reader_and_opening": heralds.tolist(),
        "X_Y_plus_minus_refusal_counts": counts.tolist(),
        "signed_phase": angle, "simultaneous_phase_radius_99": radius,
        "exact_phase": float(np.angle(coherence)),
    }


def analyzer_bank(material, settings, received, prepared, rng):
    law = np.clip(abs(np.asarray(settings).conj() @ material)**2, 0, 1)
    heralds = rng.binomial(STARTS, prepared, size=(len(law), len(prepared)))
    counts = np.array([
        rng.multinomial(n, [p*received, (1-p)*received, 1-received])
        for n, p in zip(heralds.sum(axis=1), law, strict=True)
    ])
    accepted = counts[:, :2].sum(axis=1)
    readings = counts[:, 0]/accepted
    radius = np.sqrt(log(2*FAMILY/.01)/(2*accepted))
    np.testing.assert_array_less(abs(readings-law), radius)
    return {
        "preparation_counts_by_reader_and_opening": heralds.tolist(),
        "bright_dark_refusal_counts": counts.tolist(),
        "conditional_probabilities": readings.tolist(), "simultaneous_radii_99": radius.tolist(),
        "exact_conditional_probabilities": law.tolist(),
    }


def run():
    topology, source, *_ = enroll()
    raw = CARRIER.read_bytes()
    prior = json.loads(gzip.decompress(raw))
    design = json.loads(held.DESIGN.read_text())
    assert sha256(held.DESIGN.read_bytes()).hexdigest() == prior["held_design_sha256"]
    starts = tuple(s-1 for s in design["held_parked_sweeps"])
    owners = topology["enrolled_owners"]
    paths = [path for _, path in extended_paths(topology)]
    instruments = [apparatus(path[:4]) for path in paths]
    preparation = []

    def prepare(**record):
        if record["lag"] != 0:
            return
        row = []
        for path, (modes, _, _) in zip(paths, instruments, strict=True):
            stocks = np.array([record["native_material"][j, p] for j, p in path])
            refs = modes[:3, (2, 0, 0, 0, 0, 0, 0)].T.conj()
            row.append(float(np.clip(np.prod(abs(np.sum(stocks*refs, axis=1))**2), 0, 1)))
        preparation.append(row)

    checked = replay.run(starts, record_booking=prepare, topology=topology, source=source)
    assert len(preparation) == 16
    prep_by_route = np.array(preparation).T
    labs = [np.random.default_rng(seed) for seed in SEEDS]
    results = []
    for final_port in sorted({path[-1] for path in paths}):
        i, j = [k for k, path in enumerate(paths) if path[-1] == final_port]
        ground, axial, first = instruments[i][0].T
        partner_ground, _, second = instruments[j][0].T
        np.testing.assert_allclose(abs(np.vdot(ground, second)), 1, atol=TOL, rtol=0)
        np.testing.assert_allclose(abs(np.vdot(partner_ground, first)), 1, atol=TOL, rtol=0)
        np.testing.assert_allclose(np.vdot(first, second), 0, atol=TOL, rtol=0)
        np.testing.assert_allclose([np.vdot(axial, first), np.vdot(axial, second)], 0, atol=TOL, rtol=0)
        delta = instruments[i][1][1]
        projector = np.outer(first, first.conj()) + np.outer(second, second.conj())
        supplied = np.eye(6) + (np.exp(2j*delta)-1)*projector
        native = instruments[i][2][2][1]
        chord = chord_in_receiver_frame(*[int(owners[paths[i][k][0]]["address"]) for k in (4, 5)])
        rows = []
        for k in (i, j):
            path, (modes, _, turns) = paths[k], instruments[k]
            labels = [[owners[q]["row"], p] for q, p in path]
            assert labels == prior["routes"][k]["ports"]
            swapped = modes[:, (0, 2, 1)]
            certify_positive_words(path, swapped)
            # Reuse both calibrated branches to recover a pure upper shot:
            # the second component of the vacuum superposition has weight 1/2.
            right = scalar_carrier(path, swapped, 4, 0)[1]
            received = float(2*abs(right)**2)
            np.testing.assert_allclose(received, 2.**(-12), atol=TOL, rtol=0)
            records = []
            for lab in labs:
                material = modes[:, 2]
                prepared = prep_by_route[k]
                route_clock = phase_bank(material, modes[:, 0], turns[2][1], received, prepared, lab)
                common_axis = phase_bank(material, axial, native, received, prepared, lab)
                alternate_equal_gap = phase_bank(material, axial, supplied, received, prepared, lab)
                np.testing.assert_allclose(route_clock["exact_phase"], 2*delta, atol=TOL, rtol=0)
                np.testing.assert_allclose(common_axis["exact_phase"], delta if k == i else -delta, atol=TOL, rtol=0)
                np.testing.assert_allclose(alternate_equal_gap["exact_phase"], 2*delta, atol=TOL, rtol=0)
                polars = analyzer_bank(material, (first, second, axial, chord), received, prepared, lab)
                expected = polars["exact_conditional_probabilities"]
                np.testing.assert_allclose(expected[:3], [int(k == i), int(k == j), 0], atol=TOL, rtol=0)
                assert polars["conditional_probabilities"][3] - polars["simultaneous_radii_99"][3] > .34
                records.append({"own_native_clock": route_clock, "fixed_signed_clock_against_common_axis": common_axis,
                                "supplied_common_degenerate_clock": alternate_equal_gap, "polarization_analyzers": polars})
            rows.append({"path": labels, "cold_upper_acceptance_given_preparation": received, "stations": records})

        comparison = []
        for first_lab, second_lab in zip(rows[0]["stations"], rows[1]["stations"], strict=True):
            first_read = first_lab["fixed_signed_clock_against_common_axis"]
            second_read = second_lab["fixed_signed_clock_against_common_axis"]
            splitting = first_read["signed_phase"] - second_read["signed_phase"]
            radius = first_read["simultaneous_phase_radius_99"] + second_read["simultaneous_phase_radius_99"]
            assert splitting > radius
            comparison.append({"common_positive_versus_ground_gap": splitting,
                               "simultaneous_99_difference_radius": radius})
        results.append({
            "pickup": [owners[final_port[0]]["row"], final_port[1]],
            "analyzer_order": ("first_arrived_ray", "second_arrived_ray", "common_axis", "last_gateway_chord"),
            "fixed_clock_reference_ports": list(prior["routes"][i]["ports"][q][1] for q in (2, 3)),
            "native_clock_vacuum_ray_is_second_route_upper": True,
            "routes_by_pickup": rows, "fixed_clock_spectral_split": comparison,
        })
    return {
        "lower_carrier_receipt_sha256": sha256(raw).hexdigest(),
        "held_design_sha256": sha256(held.DESIGN.read_bytes()).hexdigest(),
        "archive_sign_bits_checked": checked["original_distinct_comparison_bits_checked"],
        "archive_terminal_bits_checked": checked["original_terminal_bits_checked"],
        "seeds": SEEDS, "starts_per_setting_and_held_opening": STARTS,
        "pickups": results,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = run()
    data = (json.dumps(result, separators=(",", ":"), allow_nan=False) + "\n").encode()
    if args.write:
        OUT.write_bytes(gzip.compress(data, mtime=0))
    else:
        verify(json.loads(gzip.decompress(OUT.read_bytes())), json.loads(data))
    print("Compared distinct upper arrivals at", len(result["pickups"]), "shared pickups")
