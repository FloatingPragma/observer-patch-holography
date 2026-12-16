"""Reconstruct BK and DL by adjoint columns, independently of the forward replay."""

from collections import defaultdict
from fractions import Fraction
import json

import numpy as np

from ...dynamics import RATE, Sector
from . import rail_flux

BOUNDARIES = (
    (
        (1597177732, 1597177735, 2),
        (1597177733, 1597177735, -2),
        (1597177409, 1597177420, -1),
    ),
    (
        (1597177412, 1597177456, -1),
        (1597177432, 1597177435, 3),
        (1597177733, 1597177735, 2),
        (1597176960, 1597177728, 1),
    ),
)


def test_balanced_pullback_and_sign():
    archive = json.loads(rail_flux.OUT.read_text())
    assert archive["chart_sha256"] == rail_flux.rail.CHART
    graph = rail_flux.Chart({i: row for i, *row in archive["adjacency"]})
    home = json.loads(rail_flux.rail.FACES.read_text())["homes"]
    home["X"] = 1597177765
    core = "GA AB BC CD DE EH AJ BK DL EF GX".split()
    flux = (1, 3, 0, 1, -2, -1, -1, 0, 3, 0, -1)
    field = {(home[a], home[b]): k for (a, b), k in zip(core, flux, strict=True)}
    active = [(home["B"], home["K"]), (home["D"], home["L"])]
    jumps = dict(zip(active, (3, -3), strict=True))
    rows = [list(graph.series(edge, 2)) for edge in active]

    def lowered(row, initial):
        # Contract the pulled-back face row with A^{-1} curl(initial)/9.
        return sum(
            x * (initial.get((u, v), 0) - initial.get((v, u), 0)) / (9 * graph.area[i])
            for i, x in row.items()
            for u, v in graph.boundary[i]
        )

    # If T is the one-write electric decrement, E2=(I-3T+T²)E0.
    # series[1] gives the next row, so 2*row0+row1 contracts to 3T-T².
    base = [
        field[tap] - 2 * lowered(zero, field) - lowered(one, field)
        for tap, (zero, one, _) in zip(active, rows, strict=True)
    ]
    assert base == [Fraction(-53, 162), Fraction(1, 2)]
    response = [-lowered(row[0], jumps) for row in rows]
    assert response == [-1, 1]

    rates = []
    for trial, cycles in enumerate(BOUNDARIES):
        faces = [(graph.face(a, b), weight) for a, b, weight in cycles]
        charge = defaultdict(int)
        for (u, v), k in field.items():
            assert v in graph.rows[u]
            charge[u] += k
            charge[v] -= k
        for i, weight in faces:
            for u, v in graph.boundary[i]:
                charge[u] += weight
                charge[v] -= weight
        assert {i: q for i, q in charge.items() if q} == {
            home[s]: -3 if s in "BL" else 1 for s in "BLACEHJX"
        }

        # The extra launch fields are oriented circulations. Their full
        # transfer coefficients are precisely the entries of graph.series.
        def change(row):
            return sum(k * row.get(i, 0) for i, k in faces)

        assert [change(row[0]) for row in rows] == [0, 0]
        blank = [base[i] + change(row[2]) for i, row in enumerate(rows)]
        returned = [blank[i] + response[i] for i in range(2)]
        assert blank == ([0, 0] if trial == 0 else [-1, 1])
        assert returned == ([-1, 1] if trial == 0 else [-2, 2])

        estimate = []
        for fields in ([0, 3], blank, returned):
            total = 0
            for i, edge in enumerate(active):
                e = Fraction(fields[i])
                assert e.denominator == 1
                word = (5, 4) if i == 0 else (4, 5)
                sector = Sector([edge], dict(zip(edge, word, strict=True)), [int(e)])
                assert sector.fluxes == ((e,), (e + jumps[edge],))
                v = sector.evolve(1)
                p = abs(v[1]) ** 2
                odd = (1 - np.vdot(v, v[sector.swaps[0]]).real) / 2
                total += RATE * (0.5 - odd) / p
                if fields is returned:
                    rates.append((p, odd))
            estimate.append(total)
        launch, off, end = estimate
        assert abs(108 * (launch - end) - (-3, 3)[trial]) < 1e-12
        assert abs(108 * (off - end) - 6) < 1e-12
    # The two returned contacts both flip the detuning, at identical hop rate.
    for i in (0, 1):
        p, o = rates[i]
        q, other = rates[i + 2]
        assert abs(p - q) < 1e-12
        assert o < 0.492 < 0.508 < other and abs(o + other - 1) < 1e-12
