"""Geometry of a proposed diamond test, without inventing any diamond readout."""

import json
import numpy as np
from . import chart


def design(v, beta):
    if not 0 < beta < 1:
        raise ValueError("speed")
    u = np.column_stack((np.ones(len(v)), beta * v)) / np.sqrt(1 - beta**2)
    rows = np.vstack(([1.0, 0, 0, 0], u))
    i, j = np.triu_indices(4)
    return rows[:, i] * rows[:, j] * np.where(i == j, 1, 2)


def report():
    r = chart.report()
    _, v = chart.directions(np.array(r["matrix"]))
    g = v @ v.T
    opp = np.argmin(g, axis=1)
    first = [3, 8, 9]
    others = [
        i for i, j in enumerate(opp) if i < j and i not in first and j not in first
    ]
    axes = first + others
    odd = np.linalg.solve(v[first].T, v[others].T).T
    selected = [*axes, *opp[first].tolist()]
    held = opp[others].tolist()
    if sorted(selected + held) != list(range(12)):
        raise ValueError("orientation")
    dyads = g[np.ix_(axes, axes)] ** 2
    checks = []
    for beta in (0.25, 0.5, 0.75):
        a = design(v, beta)
        X = a[[0, *[j + 1 for j in selected]]]
        Y = a[np.array(held) + 1]
        prediction = np.column_stack((np.zeros(3), -odd, np.eye(3), odd))
        checks.append(
            dict(
                beta=beta,
                moving_rank=int(np.linalg.matrix_rank(a[1:])),
                selected_rank=int(np.linalg.matrix_rank(X)),
                prediction_error=float(np.max(abs(Y - prediction @ X))),
            )
        )
    return dict(
        receipt=r["receipt"],
        axes=axes,
        opposites=opp[axes].tolist(),
        selected=selected,
        withheld=held,
        odd_map=odd.tolist(),
        dyad_eigenvalues=np.linalg.eigvalsh(dyads).tolist(),
        max_error_multiplier=float(1 + 2 * np.max(abs(odd).sum(1))),
        design_checks=checks,
        measured_diamonds=0,
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=1, allow_nan=False))
