"""Check the Coulomb generator and the photon readout on four 10M archive witnesses."""

import argparse
from collections import Counter
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from ...row_11.large_slice.lepton_search.four_collectors import measure as aligned
from ...row_20.comparison_green.instrument import one_contact


HERE = Path(__file__).resolve().parent
RESULTS = HERE / "records.json"
AXIAL = np.eye(6)[[0, 3]]
CLICK = np.eye(6) - AXIAL.T @ AXIAL
HOST = np.eye(6)[0]
RIGHT = (HOST + 1j * np.eye(6)[1]) / np.sqrt(2)
SEAM_SIGNS = (1, -1)
TAGS = tuple(np.kron(a, b) for a in aligned.native.law.SECTORS for b in aligned.native.law.SECTORS)
SWAP = np.eye(36).reshape(6, 6, 36).swapaxes(0, 1).reshape(36, 36)
COMPARISON = [(np.eye(36) + sign * SWAP) / 2 for sign in SEAM_SIGNS]
TOL = 2e-12


def tag_transfer(case):
    outcomes = []
    for edge in case["parent_clock"]:
        mark = case["donor"]
        assert edge["a"] == mark != edge["b"]
        ports = tuple(edge["orientation"])
        p, q = ports if ports[0] == mark["port"] else ports[::-1]
        # The donor word is a singleton, so its neighbor is in the clear sector.
        # Check both possible reader directions and all vectors within either tag.
        w = aligned.turn(edge)
        step = np.kron(w, w)
        for initial in (1, 2):
            input_tag = TAGS[initial]
            for target, output_tag in enumerate(TAGS):
                ordinary = input_tag @ step.conj().T @ output_tag @ step @ input_tag
                np.testing.assert_allclose(
                    ordinary, (target == initial) * input_tag, atol=TOL, rtol=0
                )
                for observation in COMPARISON:
                    effect = observation @ step.conj().T @ output_tag @ step @ observation
                    retained = input_tag @ effect @ input_tag
                    np.testing.assert_allclose(
                        retained, (input_tag / 4 if target in (1, 2) else 0),
                        atol=TOL, rtol=0
                    )
        # The independent one-contact experiment uses the same sign-return rule.
        archived_transfer = one_contact((p, q), 1, 0, "retained").sum(axis=0)
        np.testing.assert_allclose(archived_transfer, [0, 0.5, 0.5, 0], atol=TOL, rtol=0)
        bank = edge["sign_byte"]
        assert edge["clipped_negative_count"] == min(4, bank.bit_count())
        outcomes.append({
            "ports_from_donor": [p, q],
            "sweep": edge["sweep"],
            "observed_sign_byte": bank,
            "replayed_tagword_probability_ordinary": [0, 0, 1, 0],
            "replayed_tagword_probability_retained": [0, 0.5, 0.5, 0],
        })
    return outcomes


def photon_reader(case):
    # Give the existing reader two hypothetical opposite circular inputs. Every
    # continuation with equal booked contrast conjugates these preparations.
    # This measures identifiability under exactly the deposited reader and turn.
    ray = RIGHT.copy()
    arrives = []
    control = []
    p_diff = 0.0
    sign_diff = 0.0
    linear_axes = np.eye(6)[:2].T.copy()
    mixed_signed_read = []
    route, = [arm["cycle"] for arm in case["arms"] if arm["cycle"]]
    for edge in route:
        u = aligned.turn(edge)
        np.testing.assert_allclose(u.imag, 0, atol=TOL, rtol=0)
        ray = u @ ray
        linear_axes = u @ linear_axes
        conjugate = ray.conj()
        click = [np.vdot(arm, CLICK @ arm).real for arm in (ray, conjugate)]
        minus = [(1 - abs(np.vdot(HOST, arm))**2) / 2 for arm in (ray, conjugate)]
        # Compare a coherent circular preparation with a fresh fair choice of
        # two orthogonal linear preparations, with the same recorded turns.
        mixed_click = np.trace(linear_axes.conj().T @ CLICK @ linear_axes).real / 2
        mixed_minus = (1 - np.sum(abs(HOST @ linear_axes)**2) / 2) / 2
        np.testing.assert_allclose([mixed_click, mixed_minus], [click[0], minus[0]],
                                   atol=TOL, rtol=0)
        mixed_signed_read.append(np.sum(abs(ray.conj() @ linear_axes)**2) / 2)
        p_diff = max(p_diff, abs(click[0] - click[1]))
        sign_diff = max(sign_diff, abs(minus[0] - minus[1]))
        # The co-rotated Y comparator reads the same circular orientation
        # under the two independently prepared labels, with its complement.
        ideal = abs(np.vdot(ray, conjugate))**2
        control.append([1.0, float(ideal)])
        arrives.append({
            "ports": edge["orientation"],
            "sweep": edge["sweep"],
            "archive_click_probability_both_signs": round(float(click[0]), 13),
            "crossed_swap_minus_probability_both_signs": round(float(minus[0]), 13),
        })
    assert max(sign_diff, p_diff) < TOL and max(y[1] for y in control) < TOL
    np.testing.assert_allclose(mixed_signed_read, 0.5, atol=TOL, rtol=0)
    return {
        "ordered_read_probs": arrives,
        "maximum_circular_discrimination_in_archive_channels": 0,
        "circular_control_positive_click_probabilities": [1, 0],
        "maximum_archive_discrimination_circular_vs_fair_linear_mixture": 0,
        "matched_circular_control_pure_and_linear_mixture": [1, 0.5],
    }


def run():
    archive_bytes = aligned.RECEIPT.read_bytes()
    experiment_bytes = aligned.RESULTS.read_bytes()
    archive = json.loads(archive_bytes)
    experiment = json.loads(experiment_bytes)
    assert experiment["archive_receipt_sha256"] == sha256(archive_bytes).hexdigest()
    attempts = []
    for case, result in zip(archive["cases"], experiment["cases"], strict=True):
        assert case["donor"] == result["donor"]
        case_id = case["donor"]["core_row"]
        assert sum(arm["cycle"] is not None for arm in result["arms"]) == 1
        attempts.append({
            "case": case_id,
            "coulomb_generator_read": tag_transfer(case),
            "opposite_circular_read": photon_reader(case),
        })
    return {
        "archive_etag": archive["archive_etag"],
        "prepared_circuit_receipt_sha256": sha256(experiment_bytes).hexdigest(),
        "10m_contact_receipt_sha256": sha256(archive_bytes).hexdigest(),
        "tagword_order": ("00", "01", "10", "11"),
        "cases": attempts,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = run()
    payload = json.dumps(result, indent=2, allow_nan=False) + "\n"
    if args.write:
        RESULTS.write_text(payload)
    elif payload != RESULTS.read_text():
        raise ValueError("Replayed comparisons differ from the receipt")
    counts = Counter(
        event["replayed_tagword_probability_ordinary"][1]
        for case in result["cases"] for event in case["coulomb_generator_read"]
    )
    for transfer_probability, number in counts.items():
        print(f"Ordinary tag-transfer probability {transfer_probability:g} on all {number} enrolled bookings")
    print(f"Equal archive-click laws for opposite circular references on all {len(result['cases'])} circuits")


if __name__ == "__main__":
    main()
