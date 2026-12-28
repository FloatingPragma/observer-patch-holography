"""Solve the complete three-door conservation equations on the enrolled contact books."""

from functools import cache
from pathlib import Path
import runpy
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from forecast import calibration  # noqa: E402

pivots = runpy.run_path(
    str(HERE.parents[3] / "particle_identification/charge/neighbourhood/check.py")
)["pivots"]


@cache
def response(held=()):
    """For each site, express its stock weight in common free coordinates over F3."""
    ids, edges, *_ = calibration()
    n = len(ids)
    assert all(
        len(set(j for j in row if j < n)) == sum(j < n for j in row) for row in edges
    )
    matrix = [
        tuple(j for j in row if j < n)
        for i, row in enumerate(edges)
        if ids[i] not in held
    ]
    rows = pivots(matrix)
    free = sorted(set(range(n)).difference(rows))
    weights = [{i: 1} if i in free else {} for i in range(n)]
    for i, row in sorted(rows.items(), reverse=True):
        total = {}
        for j, a in row.items():
            if j != i:
                for k, b in weights[j].items():
                    total[k] = (total.get(k, 0) - a * b) % 3
        weights[i] = {k: b for k, b in total.items() if b}
    assert len(free) + len(rows) == n
    # Independently verify all reconstructed basis vectors against every door equation.
    for eq in matrix:
        residual = {}
        for j in eq:
            for k, b in weights[j].items():
                residual[k] = (residual.get(k, 0) + b) % 3
        assert not any(residual.values())
    return ids, edges, free, weights


if __name__ == "__main__":
    for held in ((), (0, 5)):
        ids, _, free, weights = response(held)
        print(
            "held",
            held,
            "dimension",
            len(free),
            "sites with some nonzero response",
            sum(map(bool, weights)),
        )
        for u in (0, 3, 5, 7, 18):
            print(u, {ids[j]: b for j, b in weights[ids.index(u)].items()})


def instrument():
    """Fix one calibrated inventory and enroll sites by prior working contacts only."""
    ids, edges, _, responses = response()
    reference = responses[0]
    assert len(reference) == 1
    coordinate, scale = next(iter(reference.items()))
    q = [(scale * row.get(coordinate, 0)) % 3 for row in responses] + [0]
    assert q[0] == 1
    offsets = []
    for i, row in enumerate(edges):
        steps = [(q[i] - q[j]) % 3 for j in row]
        assert sum(steps) % 3 == 0
        offsets.append([0, steps[0], (steps[0] + steps[1]) % 3])
    reporters = [i for i, table in enumerate(offsets) if any(table)]
    layer = {0}
    ball = set(layer)
    for _ in range(4):
        layer = {j for i in layer for j in edges[i] if j < len(ids)} - ball
        ball.update(layer)
    enrolled = sorted(ids[i] for i in ball if ids[i] not in (0, 5))
    return ids, edges, q, offsets, reporters, enrolled
