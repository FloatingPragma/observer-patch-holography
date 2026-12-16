"""Read the energy left by a booked pulse and return on the eleven homes."""

from itertools import product
import json
from pathlib import Path

import numpy as np
from scipy.spatial.distance import pdist
from sympy import Matrix

from . import rail_work as field

OUT = Path(__file__).with_suffix(".json")
SETTLED = OUT.with_name("settled_bc.json")
FACES = [3, 5, 6, 7, 8, 9]
# On-minus-off electric contrasts in order P2,P3,P4,Q2,Q3,Q4.
USED = [0, 1, 3, 4, 5]
RECONSTRUCT = np.array(
    [
        [-9, 0, 0, 0, 0],
        [99, -81, -171, 162, 0],
        [0, 0, -18, 0, 0],
        [0, 0, 180, -162, 0],
        [9, 0, -1380, 1350, -486],
        [-99, 81, 1389, -1350, 486],
    ]
)
CLOSURE = np.array([-1275, 1242, -486, 938, -900, 324])
UNITS = 1458


def geometry():
    faces, data = field.survey()
    _, c, area = field.launch(faces, data)
    assert np.array_equal(np.flatnonzero(c.any(axis=0)), FACES)
    curl = c[:, FACES].T
    a = area[FACES]
    assert np.array_equal(a, [1, 1, 2, 1, 1, 1])
    arms = []
    for _, _, _, pilot, _ in field.rm.forecast(faces, data):
        assert np.max(abs(UNITS * pilot - np.rint(UNITS * pilot))) < 1e-9
        arms.extend(np.rint(UNITS * pilot).astype(int))
    transfer = np.array(arms)
    assert np.array_equal(RECONSTRUCT @ transfer[USED], UNITS * curl)
    assert not np.any(CLOSURE @ transfer)
    assert Matrix(curl.tolist()).rank() == 5
    assert Matrix(transfer[USED][:, [0, 1, 2, 4, 5]].tolist()).det() == 6377292
    return curl, a, transfer


def read(contrasts, *, integer=False):
    """P2, P3, Q2, Q3, Q4 in electric thirds. Round only for resolved integer pilots."""
    contrasts = np.array(contrasts, dtype=float, copy=True)
    if integer:
        # Resolve one face at a time, updating the earlier contrasts before
        # they enter a later round. The last curl follows by zero sum.
        for row, col in [(0, 0), (2, 2), (3, 3), (1, 1), (4, 4)]:
            formula = RECONSTRUCT[row]
            guess = formula @ contrasts
            contrasts[col] += (round(guess) - guess) / formula[col]
    f = RECONSTRUCT @ contrasts
    if integer:
        f = np.rint(f).astype(int)
    energy = (2 * (f @ f) - f[2] ** 2) / 1944
    predicted = (CLOSURE[USED] @ contrasts) / 486
    return f, float(energy), float(predicted)


def launches():
    record = json.loads(SETTLED.read_text())
    assert record["order"] == field.rm.NAMES
    q = np.array(record["settled_charge"])
    assert np.array_equal(q, [0, 0, -3, 0, -3, 1, 1, 1, 1, 1, 0])
    _, data = field.survey()
    pairs = [e[:2] for e in data["edges"]]
    names = ["".join(field.rm.NAMES[i] for i in link) for link in pairs]
    d = np.array([q[j] - q[i] for i, j in pairs])
    assert names == [e["name"] for e in record["edges"]]
    assert d.tolist() == [e["settled_swap_if_applied"] for e in record["edges"]]
    for bits in product((False, True), repeat=len(pairs)):
        sel = np.flatnonzero(bits)
        contacts = [k for i in sel for k in pairs[i]]
        if len(set(contacts)) == len(contacts):
            yield " ".join(names[i] for i in sel) or "empty", d * bits


def report():
    curl, a, T = geometry()
    mask = list(launches())
    j = np.array([row for _, row in mask])
    signal = j @ T.T
    f = j @ curl.T
    local = -(f * (2 // a)) @ curl  # 18 times returned electric change versus blank
    n = -np.sum(local * j, axis=1)
    assert np.array_equal(n, np.sum(f * f * (2 // a), axis=1))
    assert len(j) == 91 and len(set(n)) == 26
    assert len(np.unique(f, axis=0)) == 45
    different = pdist(n[:, None]) > 0

    def panel(columns):
        readings = signal[:, columns]
        classes, conflicts = field.groups(readings, n)
        gap = pdist(readings, "chebyshev")[different].min()
        return dict(classes=classes, conflicts=conflicts, gap=int(gap))

    by = {name: i for i, (name, _) in enumerate(mask)}
    single = np.sum(curl**2 * (2 // a)[:, None], axis=0)
    rows = {}
    for name in ("empty", "BC", "DL", "BK", "BK DL", "BC DL", "CD AJ BK EF"):
        i = by[name]
        rows[name] = dict(
            curl=f[i].tolist(),
            signals=signal[i].tolist(),
            price=int(n[i]),
            sum_of_singles=int(single @ (j[i] * j[i])),
        )
    return dict(
        release="20261203-electric-seams-v1",
        manifests=field.survey()[0]["runs"],
        charge_file=SETTLED.name,
        units=dict(electric=UNITS, price=1944),
        faces=FACES,
        areas=a.tolist(),
        transfer=T.tolist(),
        inverse=RECONSTRUCT.tolist(),
        omit_P4=CLOSURE.tolist(),
        max_error_gain=int(abs(RECONSTRUCT).sum(axis=1).max()),
        matchings=len(mask),
        distinct_curls=len(np.unique(f, axis=0)),
        prices=sorted(map(int, set(n))),
        nonadditive=int(np.sum(n != (j * j) @ single)),
        P3_Q2=panel([1, 3]),
        P4=panel([2]),
        Q=panel([3, 4, 5]),
        examples=rows,
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
