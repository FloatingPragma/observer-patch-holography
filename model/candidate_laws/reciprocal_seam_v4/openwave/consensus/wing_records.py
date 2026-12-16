"""Recover two-wing correlations from binary exchange records on three v4 guides."""

from functools import cache
from itertools import product
import json
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from ..row_26 import probe_guide as g

OUT = Path(__file__).with_suffix(".json")
# Local link 1 joins spare to first rail, link 2 joins the two rails.
PROGRAMS = ("", "2", "12")
# Each row estimates a Pauli mean from (normalization, z hit, y hit, mixed hit).
D = np.array([[1, 0, 0, 0], [1, -1, 2, -4], [1, 0, -2, 0], [-1, 2, 0, 0]])
LAUNCH = (0, 0, 4, 0, 4, 4)
SOURCE = ((3,), (2, 4), (2, 4), (3,))
# Additional settings. The second right detector reads its other logical rail.
HELD = (("", "121121", 0), ("", "111212", 1), ("2", "121121", 0), ("2", "111212", 1))


def apparatus(sheet, native):
    homes = sheet[0]
    sector, _, _, words = g.open_guide(sheet, (), (), field=0)
    assert sorted(map(tuple, words)) == list(g.WORDS) and np.all(sector.electric == 0)
    identity = np.eye(len(words), dtype=complex)

    @cache
    def step(links):
        if native:
            active = [sector.edges.index(tuple(homes[j - 1 : j + 1])) for j in links]
            return expm(-1j * sector._generator(active))
        turn = identity
        for j in links:
            swap = words.copy()
            swap[:, [j - 1, j]] = words[:, [j, j - 1]]
            order = [list(map(tuple, words)).index(tuple(w)) for w in swap]
            turn = ((1 - 1j) * turn + (1 + 1j) * turn[order]) / 2
        return turn

    return words, step


def trials(sheet, marked, native=False, register=True):
    words, step = apparatus(sheet, native)
    v = np.all(words == LAUNCH, axis=1).astype(complex)[:, None]
    for i, s in enumerate(SOURCE):
        v = step(s) @ v
        if i == 0 and marked:
            v = v * np.column_stack([words[:, 2] == 0, words[:, 2] == 4])
    counts = np.sum(words[:, :3] == 4, axis=1)
    selected = counts == 1
    missed = ~selected
    outside = selected & ((words[:, 0] != 0) | (words[:, 5] != 4))
    output = {}

    def measure(a, b, other=0, exchange=False):
        # Two local turns exchange right vacancy rails. Unregistered controls wait.
        u = step((4,)) @ (step((4,)) @ v) if exchange else v
        # One write per side while a local question is active. Pad with waits.
        for left, right in zip(a.ljust(6), b.ljust(6), strict=True):
            links = ((int(left),) if left.strip() else ()) + (
                (6 - int(right),) if right.strip() else ()
            )
            if links:
                u = step(links) @ u
        p = (u.real**2 + u.imag**2).sum(axis=1)
        # Outcomes ++,+-,-+,-- at the two selected seats, counted over ALL trials.
        code = 2 * (words[:, 1] != 4) + (words[:, 4 - other] != 0)
        table = np.array([p[(code == j) & selected].sum() for j in range(4)])
        return np.r_[table, p[missed].sum()]

    for a, b in product(PROGRAMS, repeat=2):
        output[(a or "w") + "_" + (b or "w")] = measure(
            a, b, exchange=register
        ).tolist()
    held = [measure(a, b, k).tolist() for a, b, k in HELD]
    p = (v.real**2 + v.imag**2).sum(axis=1)
    return dict(
        occupancies=[float(p[counts == n].sum()) for n in range(4)],
        leak=float(p[outside].sum()),
        records=output,
        held=held,
    )


def moments(rows):
    """Use only normalized pairs of reports, independent of the preparation."""
    flag = sum(next(iter(rows.values()))[:4])
    assert flag > 0
    r = np.full((4, 4), np.nan)
    r[0, 0] = 1.0
    for j, a in enumerate(PROGRAMS, 1):
        for k, b in enumerate(PROGRAMS, 1):
            row = np.array(rows[(a or "w") + "_" + (b or "w")])
            assert abs(sum(row[:4]) - flag) < 1e-12 and abs(sum(row) - 1) < 1e-12
            r[j, k] = row[0] / flag
            for idx, v in (((j, 0), row[0] + row[1]), ((0, k), row[0] + row[2])):
                assert np.isnan(r[idx]) or abs(r[idx] - v / flag) < 1e-12
                r[idx] = v / flag
    return r


def analyzer(seq, other):
    """Calibrate a new output on one wing alone, using the two logical rails."""
    u = np.eye(3, dtype=complex)[:, 1:]
    for link in seq:
        j = int(link) - 1
        u[[j, j + 1]] = ((1 - 1j) * u[[j, j + 1]] + (1 + 1j) * u[[j + 1, j]]) / 2
    a, b = u[1 + other]
    z = a.conjugate() * b
    return np.array(
        [
            (abs(a) ** 2 + abs(b) ** 2) / 2,
            z.real,
            -z.imag,
            (abs(a) ** 2 - abs(b) ** 2) / 2,
        ]
    )


def predict(tensor):
    # The separate held apparatus uses the original vacancy ordering.
    tensor = tensor @ np.diag([1, 1, -1, -1])
    unit = np.array([1, 0, 0, 0])
    out = []
    for a, b, k in HELD:
        x, y = analyzer(a, 0), analyzer(b, k)
        out.append(
            [float(t @ tensor @ w) for t, w in product((x, unit - x), (y, unit - y))]
        )
    return np.array(out)


def result():
    guides = g.registration()
    data = dict(
        manifest=json.loads(g.INPUTS.read_text())["manifest"],
        holders={k: s[0] for k, s in guides.items()},
    )
    for name, marked in (("conditional", False), ("marked", True)):
        row = trials(guides["1235"], marked)
        assert row["leak"] == 0
        r = moments(row["records"])
        t = D @ r @ D.T
        forecast = predict(t)
        actual = np.array(row["held"])
        assert np.max(abs(forecast * row["occupancies"][1] - actual[:, :4])) < 1e-12
        weights = np.array([1, 1, 1, -1])
        signs = np.array([1, -1, -1, 1])
        raw = trials(guides["1235"], marked, register=False)
        unturned = D @ moments(raw["records"]) @ D.T
        assert np.array_equal(t, unturned @ np.diag([1, 1, -1, -1]))
        data[name] = t.tolist()
        data[name + "_raw"] = unturned.tolist()
        data[name + "_data"] = dict(
            **row,
            raw_records=raw["records"],
            moments=r.tolist(),
            predicted=forecast.tolist(),
            conditional_chsh=float(weights @ forecast @ signs),
            complete_chsh=float(weights @ (actual[:, :4] @ signs + actual[:, 4])),
        )
    return data


if __name__ == "__main__":
    OUT.write_text(json.dumps(result(), indent=2, allow_nan=False) + "\n")
