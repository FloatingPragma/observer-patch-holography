"""Read source, absorber and two local turn-work pointers on a single booking."""

import argparse
import json
from collections import Counter
from itertools import product
from pathlib import Path

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from ...lepton_search.singleton_roles import first_internal
from ...mass_calibration_leptons.bridge_work import COLD_STORE, LEVELS, store_lift
from .. import photon_routes_replay as routes
from .. import transverse_coincidence as optical


RESULT = Path(__file__).with_name("receipt.json")
ROWS = (7961444, 7961449)
# The count-3 internal clock standard is programmed on separate copies at each owner.
CLOCK_EDGE = (0, 1)
CLOCK_COUNT = 3
TOL = 2e-12
RUNG = tuple(range(3))


def commission_clocks(owners):
    setting = np.sqrt(4 * CLOCK_COUNT / 8)
    gamma, delta = law.cell_seam_terms(CLOCK_EDGE)
    generator = (-law.THETA * (1j * setting * gamma + setting**2 * delta))[:3, :3]
    energies, basis = np.linalg.eigh(generator)
    gap = float(energies[1] - energies[0])
    np.testing.assert_allclose(np.diff(energies), gap, atol=TOL)
    turn = optical.rotation_bank(*CLOCK_EDGE)[CLOCK_COUNT, 0]
    np.testing.assert_allclose(turn @ basis, basis * np.exp(-1j * energies), atol=TOL)

    # Compare each adjacent pair against a superposition analyzer in X and Y.
    # Use separate copy banks for the two owners. These are added instruments.
    n = 2**19
    budget = np.sqrt(np.log(2 * 8 / 0.01) / (2 * n))
    calibration = []
    for owner in owners:
        assert owner["internal_clock_port"] in CLOCK_EDGE
        assert all(((owner["sector_word"] >> p) & 1) == 0 for p in CLOCK_EDGE)
        rng = np.random.default_rng(owner["row"])
        lines = []
        for low, high in ((0, 1), (1, 2)):
            wave = turn @ ((basis[:, low] + basis[:, high]) / np.sqrt(2))
            readers = [(basis[:, low] + phase * basis[:, high]) / np.sqrt(2)
                       for phase in (1, -1j)]
            p = [float(abs(np.vdot(reader, wave)) ** 2) for reader in readers]
            counts = rng.binomial(n, p)
            obs = counts / n
            assert np.max(abs(obs - p)) < budget
            phase = np.angle((2 * obs[0] - 1) + 1j * (2 * obs[1] - 1))
            assert abs(phase - gap) <= np.arcsin(2 * np.sqrt(2) * budget)
            lines.append({"rungs": [low, high], "X_Y_plus_counts": counts.tolist(),
                          "measured_gap_rad": float(phase)})
        calibration.append({"row": owner["row"], "seed": owner["row"],
                            "enrolled_clock_port": owner["internal_clock_port"],
                            "adjacent_gap_reads": lines})
    return basis, {"reference_seam": list(CLOCK_EDGE), "calibration_minus_count": CLOCK_COUNT,
                   "shots_per_quadrature": n, "family_99pct_probability_halfwidth": budget,
                   "family_99pct_phase_halfwidth_rad": float(np.arcsin(2 * np.sqrt(2) * budget)),
                   "model_gap_rad_per_reference_turn": gap, "stations": calibration}


def transitions(turn):
    # Read the outgoing work store in a fixed sharp initial level. This uses
    # the existing full unitary dilation, including its finite boundary shells.
    lift = store_lift(turn)
    result = {}
    for initial in RUNG:
        for final, store in product(RUNG, range(LEVELS)):
            p = float(abs(lift[final * LEVELS + store, initial * LEVELS + COLD_STORE]) ** 2)
            if p:
                assert final - initial == COLD_STORE - store
                result.setdefault(initial, []).append((final, store, p))
    return result


def meter(payload, turn, retained):
    """Lüders initial source total and receiver level, then both final dials and stores."""
    jumps = transitions(turn)
    stats = Counter()
    signs = Counter()
    witnesses = {}
    for source_in, receiver_in in product(range(5), RUNG):
        incoming = np.zeros_like(payload)
        for spectator, donor in product(RUNG, repeat=2):
            if spectator + donor == source_in:
                incoming[spectator, donor, receiver_in] = payload[spectator, donor, receiver_in]
        if not np.any(incoming):
            continue
        for sign in ((1, -1) if retained else (0,)):
            branch = (incoming + sign * incoming.swapaxes(1, 2)) / 2 if retained else incoming
            for spectator, donor, receiver in product(RUNG, repeat=3):
                weight = float(abs(branch[spectator, donor, receiver]) ** 2)
                if not weight:
                    continue
                for output_d, store_d, prob_d in jumps[donor]:
                    for output_r, store_r, prob_r in jumps[receiver]:
                        p = weight * prob_d * prob_r
                        loss = source_in - (spectator + output_d)
                        gain = output_r - receiver_in
                        corrected_loss = loss + (COLD_STORE - store_d)
                        corrected_gain = gain - (COLD_STORE - store_r)
                        assert corrected_loss == corrected_gain
                        stats["total"] += p
                        stats["mean_signed_corrected_rungs"] += p * corrected_loss
                        if corrected_loss < 0:
                            stats["reverse_corrected"] += p
                        if loss > 0 and gain > 0:
                            stats["raw_opposite"] += p
                        if corrected_loss > 0:
                            stats["positive_corrected"] += p
                            signs[str(sign)] += p
                        if corrected_loss == 2:
                            stats["full_gap_corrected"] += p
                        if corrected_loss > 0 and loss > 0 and gain > 0:
                            stats["raw_and_corrected"] += p
                            if loss == gain == 2 and store_d == store_r == COLD_STORE:
                                key = "equal_full_raw_gap_zero_work"
                                stats[key] += p
                                packet = [source_in, receiver_in, spectator + output_d, output_r,
                                          store_d, store_r, sign]
                                if key not in witnesses or witnesses[key][1] < p:
                                    witnesses[key] = [packet, p]
    assert abs(stats["total"] - 1) < TOL
    return {**{k: stats[k] for k in (
        "raw_opposite", "positive_corrected", "reverse_corrected", "mean_signed_corrected_rungs",
        "full_gap_corrected", "raw_and_corrected",
        "equal_full_raw_gap_zero_work")}, "positive_by_retained_sign": dict(signs),
        "example_readout": witnesses.get("equal_full_raw_gap_zero_work")}


def run():
    u, w, _, turns, archive = optical.enrollment(routes.SOURCE, *ROWS)
    census = json.loads(routes.CENSUS.read_bytes())
    owners = sorted((o for o in census["enrolled_owners"] if o["row"] in ROWS),
                    key=lambda o: o["row"])
    words, banks, frames = first_internal(tuple(int(o["address"]) for o in owners))
    packet = routes.baseline_words(json.loads(routes.SOURCE.read_bytes()), census["enrolled_owners"])
    rows = [o["row"] for o in census["enrolled_owners"]]
    np.testing.assert_array_equal(banks, packet[1][0][[rows.index(row) for row in ROWS], :30])
    d, r = archive["donor_row_port"][1], archive["receiver_row_port"][1]
    spectator = min(p for p in range(12)
                    if not ((words[0] >> p) & 1) and tuple(sorted((d, p))) in law.LABELLING)
    np.testing.assert_allclose(frames[0, d, :, 0], u, atol=TOL)
    np.testing.assert_allclose(frames[1, r, :, 0], w, atol=TOL)
    basis, clocks = commission_clocks(owners)
    stocks = [basis.conj().T @ ray for ray in (frames[0, spectator, :, 0], u, w)]
    archived = np.einsum("i,j,k->ijk", *stocks)
    blank = np.zeros((3, 3, 3), dtype=complex)
    blank[0, 0, 0] = 1
    pulse = np.zeros_like(blank)
    pulse[2, 0, 0] = pulse[0, 2, 0] = np.sqrt(0.5)
    probe_minus = pulse.copy()
    probe_minus[0, 2, 0] *= -1
    preparation_reads = [float(abs(np.vdot(reader, pulse)) ** 2)
                         for reader in (pulse, probe_minus)]
    np.testing.assert_allclose(preparation_reads, [1, 0], atol=TOL)

    coordinate_turns = [basis.conj().T @ turn @ basis for turn in turns]
    count = archive["archive_shared_byte"].bit_count()
    current = coordinate_turns[count]
    panels = {}
    for tag, source in (("archived_stock", archived), ("collective_pulse", pulse),
                        ("ground_blank", blank)):
        for arm, operator, retained in (
            ("ordinary", current, False), ("parked", np.eye(3), False),
            ("retained", current, True), ("retained_parked", np.eye(3), True),
        ):
            panels[f"{tag}/{arm}"] = meter(source, operator, retained)
    for outcome in panels.values():
        assert outcome["positive_corrected"] <= 1 + TOL
    # A changed source may change the sign-bank distribution. Condition on
    # EVERY possible common count separately, so no distribution is assumed.
    robustness = []
    for n, posted in enumerate(coordinate_turns):
        ordinary = meter(pulse, posted, False)
        retained = meter(pulse, posted, True)
        assert ordinary["positive_corrected"] == 0
        np.testing.assert_allclose(retained["full_gap_corrected"], 0.25, atol=TOL)
        robustness.append({"minus_count": n, "ordinary_raw": ordinary["raw_opposite"],
                           "ordinary_corrected": ordinary["positive_corrected"],
                           "retained_corrected_full_gap": retained["full_gap_corrected"]})
    assert panels["ground_blank/retained"]["positive_corrected"] == 0
    assert panels["archived_stock/ordinary"]["positive_corrected"] == 0
    assert panels["collective_pulse/ordinary"]["raw_opposite"] > 0
    return {"booking": archive, "spectator_port": spectator, "clocks": clocks,
            "posted_count": count, "source_phase_analyzer_plus_minus": preparation_reads,
            "probabilities_per_start": panels, "robustness_per_posting": robustness,
            "example_readout_order": ["source_before", "receiver_before", "source_after",
                                      "receiver_after", "donor_store_after", "receiver_store_after",
                                      "retained_sign"]}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true", help="refresh the checked receipt")
    args = parser.parse_args()
    result = run()
    if args.write:
        RESULT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    else:
        # BLAS implementations can differ below the numerical tolerance.
        def check(observed, expected):
            if isinstance(expected, dict):
                assert observed.keys() == expected.keys()
                for key in observed:
                    check(observed[key], expected[key])
            elif isinstance(expected, list):
                assert len(observed) == len(expected)
                for left, right in zip(observed, expected):
                    check(left, right)
            elif isinstance(expected, float):
                np.testing.assert_allclose(observed, expected, atol=TOL, rtol=0)
            else:
                assert observed == expected
        check(result, json.loads(RESULT.read_bytes()))
    print(json.dumps(result["probabilities_per_start"]["collective_pulse/retained"]))
