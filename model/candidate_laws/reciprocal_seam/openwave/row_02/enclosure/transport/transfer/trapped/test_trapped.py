"""Cross-check the archive, admissible destinations and single-contact meter."""

from fractions import Fraction as F
import json

import networkx as nx

from model.candidate_laws.reciprocal_seam.openwave.row_02.enclosure.transport.transfer.trapped import (
    measure as m,
)

DATA = json.loads(m.OUT.read_bytes())


def test_replay():
    assert DATA == m.run(DATA["sharp_rows"])
    rows = DATA["register"]
    assert sum(r["sharp_lower"] == r["vacancy"] for r in rows) == 14
    for r in rows:
        escape = (len(r["from_double"]), len(r["from_vacancy"]))
        assert escape == ((0, 0) if r["corners"] == [6, 6] else (1, 2))
    assert sum(bool(r["from_double"]) for r in rows) == 2


def test_cycles():
    # Use a separate cycle basis and paths in both directions. Every
    # circulation has zero total weight modulo the specified divisor.
    for (row, p, _, _), r in zip(m.source.cases(), DATA["register"], strict=True):
        g = nx.Graph()
        w = {}
        for i, e in enumerate(p["taps"]):
            a, b = e[0], e[3]
            g.add_edge(a, b)
            z = row[8][i][7] if i < len(row[8]) else 0
            w[a, b], w[b, a] = z, -z

        def weight(path):
            return sum(w[x, y] for x, y in zip(path, path[1:]))

        divisor = 14 if row[4] == 12 else 7
        assert all(weight(c + [c[0]]) % divisor == 0 for c in nx.cycle_basis(g))
        for key in ("double", "vacancy"):
            start = r[key]
            paths = nx.single_source_shortest_path(g, start)
            assert (
                sorted(
                    a
                    for a, path in paths.items()
                    if a != start and weight(path) % 7 == 0
                )
                == r["from_" + key]
            )
            if start == m.KEYS[3]:
                assert 3 * weight(paths[m.KEYS[6]]) % 14 == 7


def test_meter():
    trials = DATA["trials"]
    for name, t in trials.items():
        a, b, c = map(F, t["contact"])
        steady = (9 * a - 11 * b + 9 * c) / 7
        assert steady == (0 if name == "idle" else F(3, 2))
        x, z, last = [14 * (v - steady) for v in (a, b, c)]
        assert list(map(str, [x, z, last])) == t["projected"]
        y = 3 * (z - x) / 7 + x / 3
        assert str((x * x / 7 + y * y - x * y / 3) / 216) == t["line_work"]
        assert last == 11 * z / 9 - x
    dest = trials["transfer"]
    assert dest["projected"] == trials["idle"]["projected"]
    assert (
        dest["final_thirds"]
        == trials["quiet"]["final_thirds"]
        == trials["late"]["final_thirds"]
    )
    assert [trials[t]["line_work"] for t in ("transfer", "late", "quiet")] == [
        "1/24",
        "971/5832",
        "0",
    ]


def test_kick_sequence():
    # Construct the unique three kicks restoring both line coordinates with
    # total 21. After one wait y=-a/3, so two kicks cannot sum to 21 and close.
    import sympy as sp

    r = sp.Matrix([[2, 21], [-3, 9]]) / 9
    e = sp.Matrix([1, 0])
    matrix = (r**2 * e).row_join(r * e).row_join(e)
    assert (r * e).row_join(e).det() != 0
    amp = matrix.col_join(sp.ones(1, 3)).inv() * sp.Matrix([0, 0, 21])
    assert list(amp) == DATA["trials"]["transfer"]["kicks"] == [27, -33, 27]
    assert matrix * amp == sp.zeros(2, 1)
