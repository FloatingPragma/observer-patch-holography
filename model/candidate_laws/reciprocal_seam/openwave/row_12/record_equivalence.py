"""Replay the local quark records and compare two possible spatial loop readings."""

import argparse
from hashlib import sha256
import json
from math import sqrt
from unittest.mock import patch

from ...particles.standard_model import quark_channels


def replay_local_panel():
    """Retain the fixture identifiers and eligible ports, omitting the spatial readouts."""
    packet = quark_channels.OUT.read_bytes()
    archive = json.loads(packet)
    fixtures = [
        (identity, {"cells": [{"mouths": fixture["cells"][0]["mouths"]}]})
        for identity, fixture in quark_channels.fixtures()
    ]
    with patch.object(quark_channels, "fixtures", return_value=fixtures):
        replayed = quark_channels.run()
    if json.loads(json.dumps(replayed)) != archive:
        raise ValueError("Local-only replay changed the quark detector archive")
    (source,) = (f for f in replayed["fixtures"] if f["board"] == "l202")
    (pair,) = (r for r in source["fillings"] if r["occupied_labels"] == [0, 1])
    return {
        "archive_sha256": sha256(packet).hexdigest(),
        "reproduced_fillings": sum(len(f["fillings"]) for f in replayed["fixtures"]),
        "source_offset": source["birth"]["source_offset"],
        "shots_per_setting": replayed["shots_per_setting"],
        "signed_pointer_plus_by_port": pair["signed_pointer_plus_by_port"],
        "centre_plus_xy": pair["colour_centre_plus_XY"],
        "antisymmetric_clicks": pair["colour_pair_antisymmetric_clicks"],
        "charge": pair["measured_charge"],
        "centre_xy": pair["independent_colour_centre_XY"],
        "casimir": pair["measured_C2_from_swaps"],
    }


def path_class(path, edge_class):
    """Z/3 form of FourVertexControl.connection in Lean/Screen/HolonomyInterference.lean."""
    edge_labels = {(2, 3): edge_class, (3, 2): -edge_class}
    return sum(edge_labels.get(edge, 0) for edge in zip(path, path[1:])) % 3


def loop_control(edge_class):
    faces = [(0, 1, 2, 0), (0, 1, 3, 0)]
    local = [path_class(face, edge_class) for face in faces]
    closed = path_class((0, 2, 3, 0), edge_class)
    long_arm = path_class((0, 2, 3), edge_class)
    reference = path_class((0, 3), edge_class)
    if local != [0, 0] or closed != edge_class or (long_arm - reference) % 3 != closed:
        raise ValueError(
            "Four-vertex assignments disagree with the finite path identities"
        )
    # Positive Y probability for a Ramsey reader of the spatial two-path character.
    sine = (0.0, sqrt(3) / 2, -sqrt(3) / 2)[closed]
    return {
        "marked_edge_class": edge_class,
        "local_face_classes": local,
        "closed_loop_class": closed,
        "predicted_spatial_y_plus": (1 + sine) / 2,
    }


def audit():
    # Both abstract connections are independent factors of the held-detector menu.
    # They are sensitivity controls for a proposed path reader, not archived route data.
    return {
        "held_code_replay": replay_local_panel(),
        "four_vertex_spatial_controls": [loop_control(k) for k in (0, 2)],
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    result = audit()
    if args.verify:
        panel = result["held_code_replay"]
        controls = result["four_vertex_spatial_controls"]
        print(
            f"Verified the full archive, including {panel['reproduced_fillings']} fillings. "
            f"The Level 202 pair reads {panel['charge']:+.9f}. "
            f"The two mathematical controls predict spatial Y+ probabilities "
            f"{controls[0]['predicted_spatial_y_plus']:.9f} and "
            f"{controls[1]['predicted_spatial_y_plus']:.9f}."
        )
    else:
        print(json.dumps(result, indent=2))
