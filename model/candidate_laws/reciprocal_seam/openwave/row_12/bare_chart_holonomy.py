"""Compare bare spatial rechart words with the held two-colour centre measurement."""

import argparse
import json
from itertools import combinations
from pathlib import Path

import numpy as np

from model.experiments.joined_seam.current_epoch import oriented_cell_frames

from ..row_02.defect_comparison.blind_spectroscopy.phase_access import chart_operators

HERE = Path(__file__).resolve().parent
LAW = HERE.parents[1]
RESULT = HERE / "bare-chart-holonomy.json"
PAIRS = list(combinations(range(3), 2))
HELD_PAIR = (0, 1)
TOLERANCE = 1e-12


def exterior_pair(rotation):
    """Every matrix element between oriented colour pairs is a two-by-two minor."""
    return np.array([
        [
            np.linalg.det(rotation[np.ix_(outgoing, incoming)])
            for incoming in PAIRS
        ]
        for outgoing in PAIRS
    ])


def audit():
    register = json.loads((LAW / "coupled/gauge/atomic-rechart.json").read_text())
    entries = register["port_maps_and_native_word_witnesses"]
    frames = [np.array(m.evalf(), dtype=float).T for m in oriented_cell_frames()]
    frames = [frame / np.linalg.norm(frame, axis=1)[:, None] for frame in frames]
    signed = chart_operators(frames, entries)
    rotations = [colour for colour, _ in signed]
    identity = np.eye(3)
    centre = np.exp(2j * np.pi / 3)

    distinct_maps = {tuple(entry["map"]) for entry in entries}
    if len(distinct_maps) != 60 or len(rotations) != 120:
        raise ValueError("Incomplete registered chart menu")
    for entry, forward, reverse in zip(
        entries, rotations[::2], rotations[1::2], strict=True
    ):
        rotated_frame = frames[0] @ forward.T
        registered_frame = frames[0][entry["map"]]
        if not np.allclose(rotated_frame, registered_frame, atol=TOLERANCE, rtol=0):
            raise ValueError("Reconstructed word disagrees with registered port map")
        if not np.allclose(reverse @ forward, identity, atol=TOLERANCE, rtol=0):
            raise ValueError("Reconstructed return disagrees with the inverse word")
    pair_operators = [exterior_pair(rotation) for rotation in rotations]
    for operator in rotations + pair_operators:
        orthogonal = np.allclose(
            operator.T @ operator, identity, atol=TOLERANCE, rtol=0
        )
        if (
            np.max(np.abs(operator.imag)) > TOLERANCE
            or abs(np.linalg.det(operator) - 1) > TOLERANCE
            or not orthogonal
        ):
            raise ValueError("A reconstructed operator fails the proper real rotation test")

    distance = min(
        np.linalg.norm(operator - phase * identity, ord=2)
        for operator in pair_operators
        for phase in (centre, centre.conjugate())
    )
    if abs(distance - np.sqrt(3)) > TOLERANCE:
        raise ValueError("Unexpected closest two-colour chart to a nontrivial centre")
    mixed_eigenphases = sum(
        np.min(abs(np.linalg.eigvals(operator) - centre)) < TOLERANCE
        for operator in pair_operators
    )
    diagonal_signals = np.array([operator.diagonal().imag for operator in pair_operators])

    channels = LAW / "particles/standard_model/quark-channels.json"
    measurements = json.loads(channels.read_text())
    (fixture,) = (item for item in measurements["fixtures"] if item["board"] == "l202")
    (held,) = (
        item for item in fixture["fillings"]
        if tuple(item["occupied_labels"]) == HELD_PAIR
    )
    clicks = held["colour_centre_plus_XY"][1]
    measured_y = 2 * clicks / measurements["shots_per_setting"] - 1
    radius = held["centre_simultaneous_99_radius_including_compilation"]
    bare_predictions = diagonal_signals[:, PAIRS.index(HELD_PAIR)]
    closest_bare_prediction = np.min(np.abs(measured_y - bare_predictions))
    if (
        abs(measured_y - centre.conjugate().imag) > radius
        or closest_bare_prediction <= radius
    ):
        raise ValueError("Held two-colour centre and bare-chart predictions are unresolved")
    return {
        "registered_proper_port_maps": len(entries),
        "signed_chart_entries_checked": len(signed),
        "oriented_colour_pairs": [list(pair) for pair in PAIRS],
        "bare_chart_max_abs_same_pair_imaginary_quadrature": round(
            float(np.abs(diagonal_signals).max()), 12
        ),
        "minimum_operator_distance_to_either_nontrivial_scalar_centre": round(float(distance), 12),
        "signed_entries_with_one_nontrivial_third_root_eigenphase": int(mixed_eigenphases),
        "held_level202_component": fixture["birth"]["component_id"],
        "held_colour_pair": held["occupied_labels"],
        "held_centre_y_plus_clicks": clicks,
        "held_centre_shots": measurements["shots_per_setting"],
        "held_centre_y": round(measured_y, 9),
        "held_centre_y_simultaneous_99_radius_including_compilation": radius,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    result = audit()
    if args.verify:
        if result != json.loads(RESULT.read_text()):
            raise ValueError("Bare chart comparison changed")
        print("Verified all 120 signed chart entries and the held Level 202 centre comparison.")
    else:
        print(json.dumps(result, indent=2))
