"""Compare coherent one-gap arrival with the ordinary optical posting."""

import argparse
from collections import Counter
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from model.experiments.mamenas_visser_formation import dynamic_slice as sim
from ...mass_calibration_leptons.bridge_work import COLD_STORE, LEVELS, store_lift
from .. import photon_routes_held as held
from .. import photon_routes_replay as routes
from ..closed_return.__main__ import ARCHIVE, calibrate_marked, enroll


RECEIPT = Path(__file__).with_name("receipt.json")
TOL = 3e-12
SHOTS = 2**19
SEEDS = (551934, 1506043)
LABELS = ((0, 1), (1, 0))
ANALYZERS = (
    np.array([[0, 1], [1, 0]]),
    np.array([[0, -1j], [1j, 0]]),
    np.diag([1, -1]),
)
BELL = np.eye(2).ravel() / np.sqrt(2)


def read_archive():
    topology, original, cycle, _, sectors, _ = enroll()
    indices = topology["enrolled_links"]
    edge = cycle[2]
    a, b, _, _, p, q, active = indices[edge]
    assert active and sectors[2] == (1, 1)
    owners = topology["enrolled_owners"]
    # Nominate the same marked return as the sourced-field controls. Orient its
    # energy test from the lower owner row. The observer clock is calibrated
    # independently on each end.
    assert [(owners[a]["row"], p), (owners[b]["row"], q)] == [(7961447, 10), (7961450, 8)]
    start_sweeps = json.loads(held.DESIGN.read_text())["held_parked_sweeps"]
    held_count = Counter()
    baseline_words = []

    def check(**booking):
        left = int(booking["native"][edge])
        right = int(booking["parked"][edge])
        assert left == right
        np.testing.assert_array_equal(
            booking["native_material"][[a, b], [p, q]],
            booking["parked_material"][[a, b], [p, q]],
        )
        held_count[left.bit_count()] += 1
        baseline_words.append([booking["start"], booking["lag"], left])

    run = routes.run(tuple(s - 1 for s in start_sweeps), topology=topology,
                     source=original, record_booking=check)
    assert len(baseline_words) == 320
    basis, source_clock = calibrate_marked(owners[a])
    _, receiver_clock = calibrate_marked(owners[b])
    np.testing.assert_allclose(source_clock["gap_rad_per_reference_turn"],
                               receiver_clock["gap_rad_per_reference_turn"], atol=TOL, rtol=0)
    turns = [basis.conj().T @ sim.rotation(p, q, n)[3:, 3:] @ basis for n in range(9)]
    archive = {"range_manifest_sha256": sha256(ARCHIVE.read_bytes()).hexdigest(),
               "held_design_sha256": sha256(held.DESIGN.read_bytes()).hexdigest(),
               "source_and_pickup_rows_ports": [[owners[a]["row"], p], [owners[b]["row"], q]],
               "archive_comparison_bits": run["original_distinct_comparison_bits_checked"],
               "archive_terminal_bits": run["original_terminal_bits_checked"],
               "held_original_count_frequencies": [held_count[n] for n in range(9)],
               "held_original_start_lag_word": baseline_words,
               "local_clock_calibrations": [source_clock, receiver_clock]}
    return turns, archive


def joint_arrival(posted, *, retained, copy_rail=False, blank=False):
    """Project onto a paid arrival, then keep the reference and pickup rail qubit."""
    # The same chart and posted count are supplied to both replicas of the
    # gateway. The lift is genuinely unitary and preserves each local total.
    lifted = store_lift(posted)
    target = np.arange(3) * LEVELS + COLD_STORE
    unchanged_stores = lifted[np.ix_(target, target)]
    np.testing.assert_array_equal(unchanged_stores, np.diag(np.diag(posted)))
    # Two ordinary donor rails and two initially cold receiver rails.
    incoming = np.zeros((2, 3, 3, 3, 3), dtype=complex)
    for label, line in enumerate(LABELS):
        incoming[(label, *(line if not blank else (0, 0)), 0, 0)] = 1 / np.sqrt(2)
    if retained:
        # Keep the actual continuing comparator on each rail. Both even
        # signs are projected without a rail-resolving source measurement.
        branch = (incoming + incoming.swapaxes(1, 3)) / 2
        branch = (branch + branch.swapaxes(2, 4)) / 2
    else:
        branch = incoming
    # Since no fine-store reading moved, the source 1 -> 0 and receiver
    # 0 -> 1 are also exactly the separately corrected loss and gain.
    diagonal = unchanged_stores.diagonal()
    amplitudes = [
        branch[:, 0, 0, *line] * diagonal[0]**2 * np.prod(diagonal[list(line)])
        for line in LABELS
    ]
    output = np.array(amplitudes).T.ravel()
    density = np.outer(output, output.conj())
    if copy_rail:
        pickup_rail = np.tile(np.arange(2), 2)
        density *= pickup_rail[:, None] == pickup_rail
    return density


def sample_reads(rho, rng):
    probability = float(rho.trace().real)
    counts = []
    for analyzer in ANALYZERS:
        # Four coincidences plus every refusal. The same ledger event
        # is read first for all three terminal analyzer settings.
        _, basis = np.linalg.eigh(analyzer)
        diagnostic = np.kron(basis, basis)
        joint = (diagnostic.conj().T @ rho @ diagnostic).diagonal().real
        multinomial = np.maximum(np.r_[joint, 1 - probability], 0.)
        counts.append(rng.multinomial(SHOTS, multinomial / multinomial.sum()).tolist())
    frequencies = np.asarray(counts) / SHOTS
    p = 1 - frequencies[:, 4].mean()
    correlations = frequencies[:, :4] @ [1, -1, -1, 1]
    numerator = (p + correlations @ [1, -1, 1]) / 4
    return counts, float(p), float(numerator)


def run():
    turns, archive = read_archive()
    panels = []
    budget = np.sqrt(np.log(2 * len(turns) * len(SEEDS) * 3 * 4 / .01) / (2 * SHOTS))
    # The matched-minus-opposed measurement is one scalar in [-1, 1].
    # The other scalar is acceptance in [0, 1]. Both count after
    # refusals at each of the three settings; use a simultaneous radius.
    for n, rotation in enumerate(turns):
        ordinary = joint_arrival(rotation, retained=False)
        blank = joint_arrival(rotation, retained=True, blank=True)
        np.testing.assert_array_equal(ordinary, 0)
        np.testing.assert_array_equal(blank, 0)
        retained = joint_arrival(rotation, retained=True)
        traced = joint_arrival(rotation, retained=True, copy_rail=True)
        probability = float(retained.trace().real)
        assert probability > 0.1
        pure = np.outer(BELL, BELL)
        np.testing.assert_allclose(retained, probability * pure, atol=TOL, rtol=0)
        np.testing.assert_allclose(traced.trace(), probability, atol=TOL, rtol=0)
        np.testing.assert_allclose(BELL @ traced @ BELL, probability / 2, atol=TOL, rtol=0)
        assert abs(probability - abs(rotation[0, 0])**6 * abs(rotation[1, 1])**2 / 4) < TOL
        banks = []
        for seed in SEEDS:
            rng = np.random.default_rng([seed, n])
            for arm, density in (("retained", retained), ("which_rail", traced)):
                counts, p, numerator = sample_reads(density, rng)
                error = 7 * budget / 4
                lower = max(0., (numerator - error) / (p + budget))
                upper = min(1., (numerator + error) / (p - budget))
                assert (arm == "retained" and lower > .9) or (arm == "which_rail" and upper < .6)
                banks.append({"bank_seed": seed, "arm": arm, "joint_counts_and_refusal": counts,
                              "observed_paid_arrivals_per_start": p,
                              "conditional_bell_fidelity_interval_99pct": [lower, upper]})
        panels.append({"archived_posted_count_setting": n,
                       "exact_ordinary_and_blank_paid_arrivals": [0, 0],
                       "exact_retained_and_copied_rail_paid_arrival_probability": probability,
                       "exact_retained_and_copied_rail_bell_fidelity": [1, .5], "banks": banks})
    return {"archive": archive, "bank_shots_per_analyzer": SHOTS,
            "simultaneous_acceptance_radius_99pct": float(budget), "comparisons": panels}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = json.loads(json.dumps(run(), allow_nan=False), parse_float=lambda x: round(float(x), 12))
    if args.write:
        RECEIPT.write_text(json.dumps(result, separators=(",", ":")) + "\n")
    elif result != json.loads(RECEIPT.read_text()):
        raise SystemExit("The archived optical comparisons differ from the saved receipt")
    print({key: result["archive"][key] for key in ("archive_comparison_bits", "archive_terminal_bits",
                                                   "held_original_count_frequencies")})
    probabilities = [panel["exact_retained_and_copied_rail_paid_arrival_probability"]
                     for panel in result["comparisons"]]
    print("simultaneous paid arrivals and retained Bell reference:", min(probabilities), max(probabilities))


if __name__ == "__main__":
    main()
