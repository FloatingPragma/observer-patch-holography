"""Apply the finite local Maxwell source and curvature tests to the archived postings."""

import ast
import gzip
import json
import re
from pathlib import Path

import numpy as np

from model.executable_model.carrier import CELL_SEAMS, isomorphism
from model.experiments.mamenas_visser_formation import dynamic_slice as sim
from ...row_22.archive_colour_families import measure as archive


def incidence_tables():
    theorem = Path(__file__).resolve().parents[6] / "Lean/Screen/LocalFaceMaxwellAction.lean"
    match = re.search(r"def faceVertices [^\n]+\n\s*!(\[[^\]]+\])", theorem.read_text())
    if match is None:
        raise ValueError("Cannot read the committed face table")
    faces = ast.literal_eval(match.group(1))
    theorem_edges = {tuple(sorted((a, b))) for face in faces
                     for a, b in zip(face, (*face[1:], face[0]))}
    mapping = isomorphism(theorem_edges, CELL_SEAMS)
    if mapping is None:
        raise ValueError("Archived port labels do not realize the committed seams")

    boundary = np.zeros((30, 12), dtype=int)
    curvature = np.zeros((20, 30), dtype=int)
    for edge, (left, right) in enumerate(CELL_SEAMS):
        boundary[edge, left], boundary[edge, right] = -1, 1
    for i, face in enumerate(faces):
        ports = [mapping[p] for p in face]
        for a, b in zip(ports, (*ports[1:], ports[0])):
            edge = CELL_SEAMS.index(tuple(sorted((a, b))))
            curvature[i, edge] = 1 if a < b else -1
    assert len(faces) == 20 and np.all(curvature @ boundary == 0)
    assert np.all(curvature.sum(axis=0) == 0) and np.all(abs(curvature).sum(axis=0) == 2)
    # A unit loop around any one committed face survives the curvature meter.
    assert np.all(np.diag(curvature @ curvature.T) == 3)
    return boundary, curvature


def measure_owner(owner, boundary, curvature):
    word = int(owner["sector_word"])
    if int(sim.source_words(202, (int(owner["owner"]),), "native")[0]) != word:
        raise ValueError("Protected word differs from the registered native source")
    sectors = (word >> np.arange(12)) & 1
    signs = np.frombuffer(bytes.fromhex(owner["banks_hex"]), dtype="u1").reshape(1000, 33)
    tallies = np.asarray([n.bit_count() for n in range(256)])[signs[:, :30]]
    # Orient each unlike-sector booking from marked to clear and assign zero to like sectors.
    orientation = -(boundary @ sectors)
    current = tallies * orientation
    divergence = current @ boundary
    internal_only = np.ones(12, dtype=bool)
    internal_only[[p for p, _ in owner["gateways"]]] = False
    assert internal_only.sum() == 9
    first_port = np.flatnonzero(internal_only & (divergence[0] != 0))
    masks = np.frombuffer(bytes.fromhex(owner["clicks_hex"]), dtype="<u2").reshape(1000, 2)
    port_clicks = (masks[..., None] >> np.arange(12)) & 1
    seam_differences = port_clicks @ boundary.T
    face_sums = seam_differences @ curvature.T
    mixed_faces = np.any((curvature != 0) & (orientation != 0), axis=1)
    booking_loops = current @ curvature.T
    # Unlike protected sectors give exactly fair comparison signs, independently
    # of their evolving orbitals. Replay those words using only the source and draws.
    fair_draw = sim.wide_draws(202)
    for seam in np.flatnonzero(orientation):
        draws = np.concatenate([fair_draw(s, sim.INTERNAL, int(seam), (int(owner["owner"]),), sim.SHOTS)
                                for s in range(len(signs))])
        predicted = np.packbits(draws < 0.5, axis=1, bitorder="little")[:, 0]
        np.testing.assert_array_equal(predicted, signs[:, seam])
    return {
        "reported_row": int(owner["reported_row"]),
        "sweeps": int(len(signs)),
        "sweeps_with_internal_port_divergence": int(np.any(divergence[:, internal_only], axis=1).sum()),
        "max_abs_internal_port_divergence_in_booking_counts": int(abs(divergence[:, internal_only]).max()),
        "first_sweep_internal_witness_port_and_divergence": (
            [int(first_port[0]), int(divergence[0, first_port[0]])] if len(first_port) else None),
        "detector_seam_differences": int(seam_differences.size),
        "nonzero_detector_seam_differences": int(np.count_nonzero(seam_differences)),
        "detector_face_sums": int(face_sums.size),
        "nonzero_detector_face_sums": int(np.count_nonzero(face_sums)),
        "unlike_seam_booking_words_replayed_without_material": int(len(signs) * np.count_nonzero(orientation)),
        "mixed_sector_face_sums": int(len(signs) * mixed_faces.sum()),
        "nonzero_booking_face_sums": int(np.count_nonzero(booking_loops)),
    }


def measure():
    run = json.loads(archive.RUN.read_text())
    with gzip.open(archive.RECEIPT, "rt") as source:
        document = json.load(source)
    owners = document["excerpts"]
    archive.verify_excerpt(owners, run["archive"], document["source"])
    boundary, curvature = incidence_tables()
    return [measure_owner(owner, boundary, curvature) for owner in owners]


if __name__ == "__main__":
    print(json.dumps(measure(), indent=2))
