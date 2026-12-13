"""Which additive prices can a fixed-duration comparison possibly recover?"""

from collections import Counter

import sympy as sp

from ....reciprocal_seam.electric import repair_terms, swap_term
from ...research.free_records.box import cli
from ..local_energy import binding


def stock(a, b):
    return sp.Matrix(
        [sum(1 <= x <= 3 for x in (a, b)), *((a, b).count(i) for i in (4, 5, 6)), 0]
    )


def rank(rows, targets):
    r = sp.Matrix(rows).rank()
    return int(sp.Matrix(rows + targets).rank() - r)


def read(mounted=False):
    # Grant an ideal measurement of the cost of every elementary change,
    # even where the available instruments can do less.
    counts = Counter()
    for i in range(7):
        for j in range(7):
            for q in (*repair_terms(i, j), swap_term(i, j)):
                counts[tuple(map(int, stock(q.left, q.right) - stock(i, j)))] += 1
    turn = [0, -1, 1, 0, 1]
    rows = [list(v) for v in counts] + [turn]
    load = [1, 1, 1, 2, 0]
    upper = [0, 1, 0, 1, 1]
    colour = [1, 0, 0, 0, 0]
    silent = [load, upper, colour]
    assert sp.Matrix(rows) * sp.Matrix(silent).T == sp.zeros(len(rows), len(silent))
    assert sp.Matrix(rows).rank() + sp.Matrix(silent).rank() == 5
    n, p = [6, 1, 2, 0, 0], [6, 2, 1, 0, 0]
    diff = [b - a for a, b in zip(n, p, strict=True)]
    store = [0, 0, 0, 0, 1]
    contrasts = {
        "two_bodies": [n, p],
        "positive_minus_neutral": [diff],
        "upper": [[0, 1, 0, 0, 0]],
    }
    controls = {
        "existing_upper_bound": rows,
        "plus_known_store": rows + [store],
        "plus_store_and_neutral_anchor": rows + [store, n],
    }
    gaps = {
        name: {key: rank(table, targets) for key, targets in contrasts.items()}
        for name, table in controls.items()
    }
    shifts = sp.Matrix([n, p]) * sp.Matrix([load, upper]).T
    assert abs(shifts.det()) == 9
    return dict(
        manifest_sha256=binding.apparatus(mounted)["manifest_sha256"],
        units=["colours", "uppers", "lowers", "doubles", "store_plus_three_thirds"],
        native_columns=[dict(change=list(v), terms=num) for v, num in counts.items()],
        granted_turn=turn,
        silent_directions=silent,
        body_shifts=[[int(x) for x in r] for r in shifts.tolist()],
        independent_prices_missing=gaps,
        rest_energy=None,
        rest_energy_MeV=None,
    )


if __name__ == "__main__":
    cli(read, __file__)
