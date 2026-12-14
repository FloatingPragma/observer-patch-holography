import json
from collections import Counter

import numpy as np

from . import quiet_stars as stars

DATA = json.loads(stars.OUT.read_text())


def test_census():
    assert stars.read() == DATA
    assert DATA["settled_charge_sum_thirds"] == -2338
    for name, counts in (
        ("strict", (218, 136, 19, 0)),
        ("quiet", (6571, 4070, 454, 58)),
    ):
        s = DATA[name]
        assert (s["contacts"], s["six"], s["middle"], s["inventory"]) == counts
        assert s["middle_charges"] == s["middle_stocks"] == 0
    assert Counter(r["stocks"][:2] for r in DATA["strict_middle"]) == {
        "LU": 8,
        "UL": 11,
    }
    assert len(DATA["middle_inventory"]) == 4


def test_independent_oriented_scan():
    # Both orientations in raw port order. Only the L-first pattern counts.
    with np.load(stars.step.s.RUNS / "level4-seed2026120113.npz") as data:
        g, r, e = (data[k] for k in ("neighbors", "primary_rows", "electric"))
    full = np.all((r[:, 4:7] >> 4) < 2, axis=1)
    a, slot = np.nonzero(full[:, None] & full[g])
    b = g[a, slot]
    assert len(a) == 2 * (136 + 4070)

    def arms(x, y):
        return g[x][g[x] != y[:, None]].reshape(-1, 2)

    ix = np.column_stack((a, b, arms(a, b), arms(b, a)))
    q = (e[ix, 6] == [-3, 1, 1, 1, 0, 0]).all(axis=1)
    loads = r[ix[q], 1]
    assert len(loads) == DATA["quiet"]["charges_only"] == 14
    assert (loads[:, 0] == 2).sum() == 6
    assert (loads[:, 4:] == 1).any(axis=1).sum() == 11
    match = ix[q][(loads == [1, 1, 1, 1, 0, 0]).all(axis=1)]
    assert match[:, :2].tolist() == [[4182, 4188], [4655, 4653]]
    assert (r[match, 3] == 255).all()  # No strict partner on any of the six.
    assert DATA["quiet"]["initial"] == 3
    (lost,) = DATA["lost"]
    assert lost["sites"][3] == 695 and g[695, r[695, 3]] == 692
    assert (lost["before"], lost["stocks"]) == ("CLVVCC", "CLVLCC")


def test_tree_lift_and_orders():
    first, second = DATA["matches"]
    assert first["depths"] == [44, 21, 36, 35, 45]
    assert second["depths"] == [26, 24, 25, 17, 43]
    assert first["stocks"] == "LCCCVV" and second["stocks"] == "CLVVCC"
    incidence = np.zeros((6, 5), dtype=int)
    for k, (i, j) in enumerate(DATA["edges"]):
        incidence[i, k], incidence[j, k] = 1, -1
    assert abs(round(np.linalg.det(incidence[1:]))) == 1
    for row in (first, second):
        assert (incidence @ row["zero_exterior_flux"]).tolist() == row["charges"]
