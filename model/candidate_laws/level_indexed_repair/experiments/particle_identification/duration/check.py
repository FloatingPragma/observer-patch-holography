"""Certify distances to the eighth periodic collecting candidate inside every depth-six block."""

import argparse
from collections import deque
import json
from pathlib import Path
import sys

import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import shortest_path

HERE = Path(__file__).resolve().parent
CANDIDATE = HERE.parents[2]
sys.path.insert(0, str(CANDIDATE))
from screen import Screen

BLOCK = 4**6
MODULUS = 257
EXEMPT = 7


def local_graph():
    all_edges = Screen(6).across
    blocks = []
    for face in range(20):
        first = face * BLOCK
        rows = all_edges[first : first + BLOCK] - first
        blocks.append(np.where((rows >= 0) & (rows < BLOCK), rows, -1))
    assert all(np.array_equal(blocks[0], rows) for rows in blocks)
    rows = blocks[0]
    origins, sides = np.nonzero(rows >= 0)
    targets = rows[origins, sides]
    graph = csr_matrix(
        (np.ones(len(origins)), (origins, targets)), shape=(BLOCK, BLOCK)
    )
    assert (graph != graph.T).nnz == 0
    return rows, graph


def independent_distances(neighbours, home):
    distance = {home: 0}
    queue = deque([home])
    while queue:
        site = queue.popleft()
        for target in neighbours[site]:
            target = int(target)
            if target != -1 and target not in distance:
                distance[target] = distance[site] + 1
                queue.append(target)
    assert len(distance) == BLOCK
    return distance


def analyze():
    rows, graph = local_graph()
    maxima = np.zeros(EXEMPT + 1, dtype=int)
    witness = None
    for residue in range(MODULUS):
        # These are exactly the candidate home offsets inside a physical block
        # starting at b when b + residue is 139 mod 257.
        candidates = np.arange(residue, BLOCK, MODULUS)
        assert len(candidates) > EXEMPT
        dist = shortest_path(
            graph, unweighted=True, directed=False, indices=candidates, method="D"
        )
        assert np.isfinite(dist).all() and np.array_equal(dist, dist.astype(int))
        ranked = np.sort(dist, axis=0)[: EXEMPT + 1].astype(int)
        worst = ranked.max(axis=1)
        if witness is None or worst[-1] > maxima[-1]:
            home = int(ranked[-1].argmax())
            independent = independent_distances(rows, home)
            assert [independent[int(i)] for i in candidates] == dist[:, home].astype(
                int
            ).tolist()
            witness = dict(
                residue=residue,
                localHome=home,
                candidatesByDistance=sorted(
                    (independent[int(i)], int(i)) for i in candidates
                ),
            )
        maxima = np.maximum(maxima, worst)
    # All residues can be reached when the depth has sufficiently many parent homes.
    assert len({(139 - BLOCK * i) % MODULUS for i in range(MODULUS)}) == MODULUS
    return dict(
        blockSize=BLOCK,
        checks=BLOCK * MODULUS,
        distanceUpperByExemptionCount=maxima.tolist(),
        anySourceCreditUpper=3 * int(maxima[-1]),
        releasedAtReceiverReturnUpper=3 * int(maxima[-1]) - 1,
        attainedWithinBlockWitness=witness,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    result = analyze()
    result = json.loads(json.dumps(result))
    filename = HERE / "readings.json"
    if parser.parse_args().write:
        filename.write_text(json.dumps(result, indent=2) + "\n")
    else:
        assert result == json.loads(filename.read_text())
    print(result)
