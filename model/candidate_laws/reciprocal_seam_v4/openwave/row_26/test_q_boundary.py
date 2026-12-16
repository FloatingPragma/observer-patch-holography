"""An exact nonconstant rescaling invisible to all complete potential rows."""

from fractions import Fraction as F

from sympy import ZZ
from sympy.polys.matrices import DomainMatrix

from . import q_release


def test_harmonic_extension_on_measured_dual():
    p, h, panel, _ = q_release.apparatus()
    assert p.faces["runs"]["level202-r3000"] == (
        "4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47"
    )
    g = p.chart
    tap = tuple(p.reg["panels"]["Q"]["tap"])
    strip = g.index[tap[::-1]], g.index[panel.edges[1]], g.index[h["K"], h["B"]]
    assert strip == (12, 3, 1)
    assert g.index[1597174424, 1597174448] == 105
    # Count shared darts separately. Missing opposite faces are unknown.
    adj = [[g.index.get(d[::-1], -1) for d in rim] for rim in g.boundary]
    interior = [i for i, row in enumerate(adj) if -1 not in row]
    boundary = {i for i, row in enumerate(adj) if -1 in row}
    assert (len(adj), len(interior), len(boundary)) == (123, 77, 46)
    assert sum(row.count(-1) for row in adj) == 148
    assert sum(len(row) - row.count(-1) for row in adj) == 2 * 424
    reached = {strip[-1]}
    for depth in range(5):
        assert reached.isdisjoint(boundary)
        reached = reached | {j for i in reached for j in adj[i]}
    assert reached == set(range(123))

    # Solve for a−1 with Dirichlet data 1 at face 105 and 0 elsewhere.
    assert 105 in boundary
    matrix = DomainMatrix.from_list(
        [
            [len(adj[i]) * int(i == j) - adj[i].count(j) for j in interior]
            for i in interior
        ],
        ZZ,
    )
    rhs = DomainMatrix.from_list([[adj[i].count(105)] for i in interior], ZZ)
    numerators, den = matrix.solve_den(rhs, method="rref")
    a = {i: F(1 + (i == 105)) for i in boundary}
    for i, (n,) in zip(interior, numerators.to_list(), strict=True):
        a[i] = 1 + F(int(n), int(den))
    assert all(1 < a[i] < 2 for i in interior)
    assert [10**9 * a[i] // 1 for i in strip] == [1098557328, 1072748818, 1050101231]

    # Direct rational check. Truncation to known links is only a control
    # on the boundary. The 77 complete rows need no exterior assumption.
    u = {i: a[i] * sum(a[i] - a[j] for j in row if j >= 0) for i, row in enumerate(adj)}
    assert all(u[i] == 0 for i in interior)
    assert u[105] > 0 and all(u[i] < 0 for i in boundary - {105})
    assert sum(u[i] / a[i] for i in a) == 0
    assert sum(u.values()) == sum(
        (a[i] - a[j]) ** 2 for i, row in enumerate(adj) for j in row if j > i
    )
