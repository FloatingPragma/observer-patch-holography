"""Independent pulse preparation, exterior seam readings and completion checks."""

from fractions import Fraction as Q
import json
from pathlib import Path

import pytest
import sympy as sp

from model.candidate_laws.reciprocal_seam.openwave.row_28.central_capacity import (
    measure as writer,
)
from model.candidate_laws.reciprocal_seam.openwave.row_28.redistribution.local import (
    read,
)

SAVED = json.loads(Path(__file__).with_name("record.json").read_bytes())
ROWS = dict(json.loads(read.PORTS.read_bytes())["rows"])
HOME = read.survey.START


def test_receipt():
    assert read.measure() == SAVED
    assert SAVED["minimum_exterior_weight"] == "19"
    lower = sp.Matrix(SAVED["excess_form_lower_bound"])
    assert lower.is_positive_definite
    assert [str(lower[:i, :i].det()) for i in (1, 2, 3)] == SAVED["leading_minors"]


def test_missing_or_changed_column():
    cols, corners, _ = read.survey.restore()
    indices = [r["face"] for r in SAVED["columns"]]
    for j in indices:
        with pytest.raises(AssertionError):
            read.certify(
                ROWS, cols, [c + int(i == j) for i, c in enumerate(corners)], indices
            )
    for missing in SAVED["contacts"]:
        with pytest.raises(AssertionError):
            read.observe(
                cols,
                [Q(c, 6) for c in corners],
                SAVED["front"],
                [j for j in indices if j != missing],
            )


def test_integer_resolution():
    scaled = 54 * sp.Matrix(SAVED["signed_returns"])
    assert scaled.det() != 0 and all(v.is_integer for v in scaled)
    assert max(map(abs, scaled[:, 1])) == 1


def loop(col):
    successors = dict(e[::s] for e, s in col.items())
    route = [HOME]
    for _ in col:
        route.append(successors[route[-1]])
    assert route[-1] == HOME and len(set(route)) == len(col)
    return route[:-1]


@pytest.mark.parametrize(
    "turns", [(0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1), (1, -2, 3), (-1, 2, -3)]
)
def test_booked_writer_and_exterior_receivers(turns):
    cols, corners, _ = read.survey.restore()
    front = SAVED["front"]
    rings = [loop(cols[j]) for j in front]
    graph = {
        u: {s: v for s, (v, _, status) in enumerate(row) if status != 3 and v in ROWS}
        for u, row in ROWS.items()
    }
    seams = sorted((u, v) for u, row in graph.items() for v in row.values() if u < v)
    rim = sorted(set().union(*(cols[j] for j in front)))
    c = sp.Matrix([[cols[j].get(e, 0) for j in front] for e in rim])
    stocks, ref = writer.calibration(graph, seams, rings, rim, c, c.T * c, homes=[HOME])
    matter = stocks.copy()
    field = writer.ElectricField(seams, ref)
    for ring, n in zip(rings, turns, strict=True):
        if n < 0:
            ring = [HOME, *reversed(ring[1:])]
        for _ in range(abs(n)):
            for u, v in writer.edges(ring):
                term = writer.swap_term(matter[u], matter[v], field.read(u, v))
                matter[u], matter[v] = term.left, term.right
                field.apply_term(u, v, term)
            assert matter == stocks
    # Read differential flux against parked stock and divide by one -3 turn's magnitude.
    x = {e: Q(field.read(*e) - ref[e], 3) for e in seams}
    assert all(
        x[e] == sum(n * cols[j].get(e, 0) for j, n in zip(front, turns, strict=True))
        for e in seams
    )
    mag = [
        -sum(t * x[e] for e, t in col.items()) / Q(count, 2)
        for col, count in zip(cols, corners, strict=True)
    ]
    assert sum(v * c for v, c in zip(mag, corners, strict=True)) == 0

    def read_exterior(values):
        result = []
        for station in SAVED["exterior_seams"]:
            e = tuple(station["seam"])
            assert x[e] == 0
            result.append(
                sum(v * col.get(e, 0) for v, col in zip(values, cols, strict=True)) / 3
            )
        return sp.Matrix(result)

    out = read_exterior(mag)
    assert sp.Matrix(SAVED["signed_returns"]).inv() * out == sp.Matrix(turns)
    assert 324 * max(map(abs, out)) >= max(map(abs, turns))
    # At the same exterior total on this finite list, suppress all differences.
    avg = -sum(corners[j] * mag[j] for j in front) / sum(
        c for j, c in enumerate(corners) if j not in front
    )
    assert read_exterior(
        [v if j in front else avg for j, v in enumerate(mag)]
    ) == sp.zeros(3, 1)
