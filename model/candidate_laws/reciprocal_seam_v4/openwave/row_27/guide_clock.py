"""Read hidden sweep labels from a BC colour comparison on the G release."""

from itertools import combinations
import json
from pathlib import Path

import numpy as np

from ..row_04 import rail_tag

OUT = Path(__file__).with_suffix(".json")
CUT = np.array([1 if h in "GABJK" else -1 for h in rail_tag.NAMES])
DATES = (3, 4, 5, 6, 7, 9)
# In lexicographic order of pairs of DATES. Verified by interval minors.
WEIGHTS = (-12, -28, 16, 2, -51, -38, -15, 13, 32, -52, 14, -11, -68, -28, 37)


def sweeps():
    sector, order = rail_tag.guide(1)
    eye = np.eye(len(order))
    unit = np.column_stack([sector.evolve(5, eye[k])[order] for k in order])
    return [np.linalg.matrix_power(unit, j) for j in range(11)]


def form(v, i, j):
    """Kij for any real mask f is f.T @ form @ f."""
    raw = v[j][:, 0].conj()[:, None] * v[j - i] * v[i][:, 0]
    return (raw + raw.T) / 2


def triangle(panel, i, j):
    product = panel[0, i] * panel[i, j] * panel[0, j].conjugate()
    return product / abs(product)


def closest(panel, dates):
    points = {times: triangle(panel, *times) for times in dates}
    gap, a, b = min(
        (abs(points[a] - points[b]), a, b) for a, b in combinations(points, 2)
    )
    return dict(count=len(points), closest=[list(a), list(b)], chord=float(gap))


def optical(panel):
    p = abs(panel[0, 3] * panel[6, 9])
    return [
        float(np.sqrt(p / abs(panel[0, 6] * panel[3, 9]))),
        float(1 + np.sqrt(p / abs(panel[0, 9] * panel[3, 6]))),
    ]


def report():
    v = sweeps()
    k = {ij: CUT @ form(v, *ij) @ CUT for ij in combinations(range(11), 2)}
    cert = sum(
        w * form(v, i, j).imag[1:, 1:]
        for w, (i, j) in zip(WEIGHTS, combinations(DATES, 2), strict=True)
    )
    prior = json.loads(rail_tag.OUT.read_bytes())
    assert prior["rail_tags_sha256"] == rail_tag.TAGS
    rows = prior["sample"]["rows"]
    hits = [
        next(r[4] for r in rows if r[:4] == ["G", marked, "12+", False])
        for marked in (False, True)
    ]
    index = rail_tag.NAMES.index("J")
    return dict(
        homes=rail_tag.NAMES,
        negative="CDEHLF",
        sweep_writes=5,
        panel_i_j_X_Y=[
            [i, j, round(float(z.real), 12), round(float(z.imag), 12)]
            for (i, j), z in k.items()
        ],
        fixed_last=closest(k, [(i, 9) for i in range(1, 9)]),
        both_hidden=closest(k, combinations(range(2, 11), 2)),
        J_at_sweeps_1_through_10=[float(abs(u[index, 0]) ** 2) for u in v[1:]],
        third_sweep=dict(
            source=rail_tag.TAGS,
            trials_each=prior["sample"]["shots"],
            free_marked_hits=hits,
            marked_prediction=float(
                np.linalg.matrix_power(abs(v[1]) ** 2, 3)[index, 0]
            ),
            simultaneous_error=prior["simultaneous_error"],
        ),
        chord_sides=optical(k),
        witness=dict(
            dates=list(DATES),
            weights=list(WEIGHTS),
            smallest=float(np.linalg.eigvalsh(cert)[0]),
        ),
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=1))
