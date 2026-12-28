"""Independent distance check; run here with `python3 -I -B intervals.py` and NumPy.

Subdivide a planar triangular face, numbering its four children in the order
of screen._refine. Only the incidence pattern and this numbering are used.
An affine image of the triangle with vertices (0,0), (N,0), (0,N) has that
pattern for N=2**depth. The integer grid lines in the three coordinates
x, y, z=N-x-y cut the triangle into its fine cells. Name a cell by the floors
of these three coordinates at its centroid. Two cells differ by exactly one
such coordinate at every shared side. Any path must cross all lines separating
the cells. Conversely choose interior endpoints with a segment missing all
grid vertices. The parent is convex, and this segment crosses exactly the
separating lines, each once. Thus their graph distance *inside the parent*
is the sum of absolute differences of the three coordinates.

On a complete level >=6, the 4096 descendants of one ancestor have consecutive
physical home numbers. The modulo-257 collector recipe with at most seven
exemptions therefore needs the eighth closest candidate. A lifted side step
switches lanes, and both lanes drain at an unprotected collector. The
candidate distance gives a ceiling, irrespective of shortcuts outside the
block. The single-surplus rotor excursion argument then bounds a receiver's
receipts by three times that distance on an otherwise parked bank with no more
grants. For the optional canonical whole-level placement, the five source
homes are in distinct original faces and the two readers are at 0 and 3,
both outside the drain residue. In that case one exemption per block suffices.
The executable has a separate bounded Level 202 preparation.
"""

import json
from pathlib import Path

import numpy as np


def cell_coordinates(depth):
    side = 2**depth
    triangles = np.array([[(0, 0), (side, 0), (0, side)]])
    for _ in range(depth):
        a, b, c = triangles.transpose(1, 0, 2)
        ab, bc, ca = (a + b) // 2, (b + c) // 2, (c + a) // 2
        triangles = np.stack(
            (a, ab, ca, b, bc, ab, c, ca, bc, ab, bc, ca), axis=1
        ).reshape(-1, 3, 2)
    x, y = triangles.sum(axis=1).T  # Three times the two centroid coordinates.
    coords = np.column_stack((x, y, 3 * side - x - y)) // 3
    assert len(set(map(tuple, coords))) == 4**depth
    return coords


def rank_distances(coords, ranks):
    maxima = np.zeros(ranks, dtype=int)
    witness = None
    for residue in range(257):
        candidates = np.arange(residue, len(coords), 257)
        assert len(candidates) >= ranks
        distances = np.abs(coords[candidates, None, :] - coords[None, :, :]).sum(axis=2)
        ranked = np.sort(distances, axis=0)[:ranks]
        worst = ranked.max(axis=1)
        if witness is None or worst[-1] > maxima[-1]:
            home = int(ranked[-1].argmax())
            by_distance = sorted(
                (int(d), int(c)) for d, c in zip(distances[:, home], candidates)
            )
            witness = dict(
                residue=residue, localHome=home, candidatesByDistance=by_distance
            )
        maxima = np.maximum(maxima, worst)
    return maxima.tolist(), witness


def main():
    # No native neighbour table or SciPy shortest-path routine enters either calculation.
    depth_five, _ = rank_distances(cell_coordinates(5), 3)
    depth_six, witness = rank_distances(cell_coordinates(6), 8)
    assert depth_five == [52, 60, 62] and depth_six == [31, 60, 62, 65, 78, 90, 93, 94]
    # Compare the independently calculated distances and maximizing witness to the deposited BFS/Dijkstra results.
    certificate = json.loads(Path(__file__).with_name("readings.json").read_bytes())
    assert depth_six == certificate["distanceUpperByExemptionCount"]
    assert json.loads(json.dumps(witness)) == certificate["attainedWithinBlockWitness"]
    assert len({(139 - 4**6 * i) % 257 for i in range(257)}) == 257
    assert 3 * depth_six[-1] == certificate["anySourceCreditUpper"]
    print(f"Depth-six maximum distances by rank: {depth_six}.")
    print(
        f"At most seven exemptions: {3 * depth_six[-1]} receipts; at most one: {3 * depth_six[1]}."
    )
    print(
        f"Depth-five cross-check: {depth_five}; eighth-nearest witness: offset "
        f"{witness['residue']}, home {witness['localHome']}."
    )


if __name__ == "__main__":
    main()
