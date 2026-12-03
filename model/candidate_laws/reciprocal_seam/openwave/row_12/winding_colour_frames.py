"""Evaluate desired and one-sided chart orientations on the two local colour detectors."""

from argparse import ArgumentParser
from hashlib import sha256
import json

import numpy as np

from model.experiments.joined_seam.current_epoch import oriented_cell_frames
from ..row_02.defect_comparison.blind_spectroscopy.phase_access import chart_operators
from .archived_gate_comparison import EXPECTED_MANIFEST, HERE, check
from .unselected_colour_exchange import operators

OUTPUT = HERE / "winding-colour-frames.json"


def run():
    evidence = json.loads((HERE / "winding-colour-readout.json").read_bytes())
    calibration = (HERE.parents[1] / "coupled/gauge/atomic-rechart.json").read_bytes()
    registered = json.loads(calibration)["port_maps_and_native_word_witnesses"]
    home, donor, stationary = (
        evidence["observers"][s] for s in ("home", "donor", "stationary")
    )
    check(
        (home, donor, stationary) == (48006002, 48006004, 48006007)
        and evidence["native_manifest_sha256"] == EXPECTED_MANIFEST,
        "Different native gateway",
    )
    # The opening archive records chart 30 from the booked initiator's port 8 to the donor's port 10.
    # verify_winding_colour_readout.mjs reads this pointer directly from the signed native material row.
    check(
        registered[15]["map"][8] == 10
        and evidence["observers"]["booked_mouths_home_donor"] == [8, 10],
        "Chart does not map the agreed native mouths",
    )
    frames = [
        np.asarray(matrix.evalf(), dtype=float).T for matrix in oriented_cell_frames()
    ]
    frames = [frame / np.linalg.norm(frame, axis=1)[:, None] for frame in frames]
    signed = chart_operators(frames, registered)
    identity = np.eye(3)
    check(
        np.linalg.norm(signed[31][0] @ signed[30][0] - identity) < 1e-12,
        "Wrong inverse chart",
    )
    odd, _, basis_readers = operators()
    unit = np.eye(9)
    specimens = {
        "antisymmetric_RG": np.array([(unit[1] - unit[3]) / np.sqrt(2)]),
        "symmetric_RG": np.array([(unit[1] + unit[3]) / np.sqrt(2)]),
        "two_independent_colours": unit,
    }
    arms = {}
    for label, chart, alignment in [
        ("matched", 0, "one"),
        ("one_sided_chart_30", 30, "one"),
        ("one_sided_chart_31", 31, "one"),
        ("both_aligned_chart_30", 30, "both"),
    ]:
        colour = signed[chart][0]
        relative = np.kron(colour, colour if alignment == "both" else identity)
        readings = {}
        for name, states in specimens.items():
            states = states @ relative.T
            matches = []
            for reader in basis_readers:
                local = np.abs(states @ reader.T) ** 2
                matches.append(float(local[:, [0, 4, 8]].sum(axis=1).mean()))
            probability = np.mean(matches)
            calibrated = float(
                np.einsum("bi,ij,bj->b", states.conj(), odd, states).mean().real
            )
            check(
                abs(calibrated - (1 - 2 * probability)) < 1e-12,
                "Parity/calibration mismatch",
            )
            readings[name] = dict(
                equal_by_basis=[round(x, 12) for x in matches],
                mean_equal=round(probability, 12),
                apparent_odd=round(calibrated, 12),
            )
        check(
            readings["two_independent_colours"]["mean_equal"] == round(1 / 3, 12),
            "Mixed baseline changed",
        )
        arms[label] = readings
    for name in specimens:
        check(
            arms["matched"][name]["mean_equal"]
            == arms["both_aligned_chart_30"][name]["mean_equal"],
            "Common frame change affected the averaged comparison",
        )
    check(
        arms["matched"]["antisymmetric_RG"]["mean_equal"] == 0
        and arms["matched"]["symmetric_RG"]["mean_equal"] == 0.5,
        "Aligned controls failed",
    )
    return dict(
        schema="oph.ow12.winding-colour-frames.v1",
        run=evidence["run"],
        release=evidence["release"],
        native_manifest_sha256=EXPECTED_MANIFEST,
        observers=evidence["observers"],
        colour_frame_register_sha256=sha256(calibration).hexdigest(),
        forward_signed_chart=30,
        inverse_signed_chart=31,
        primary_witness="Raw addresses, depth and booked chart checked in verify_winding_colour_readout.mjs",
        arms=arms,
        scope="These are exact-model probabilities evaluated numerically for ideal bases. The original booked material pointer maps one physical gateway mouth to the other. The original idle electric cohort supplies a full swap and its signed flux. The adjacent spectator shares an enrolled home comparison. The four common colour bases and their joint alignment are a commissioned instrument. The independent-colour mean is unchanged by arbitrary separate local unitaries because the conditional two-stock density is I9/9. Matching that mean alone cannot verify the common frame.",
    )


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    result = run()
    receipt = json.dumps(result, indent=2) + "\n"
    if args.verify:
        check(receipt == OUTPUT.read_text(), "Relative-frame result changed")
    else:
        OUTPUT.write_text(receipt)
    for key, values in result["arms"].items():
        print(key, [x["mean_equal"] for x in values.values()])
