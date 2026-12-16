"""Single-visit signal ranks and sharp-word separations with hidden kicks."""

from functools import cache

import sympy as sy

from . import q_exterior, q_snapshot

EPS = sy.Rational(1, 100000)


@cache
def apparatus():
    g, kicks, panels = q_exterior.apparatus()
    assert kicks[1] == q_snapshot.AB
    # BC and CD have the same oriented incident faces on this registration.
    assert all(
        g.index[d] == g.index[e]
        for d, e in ((kicks[2], q_snapshot.CD), (kicks[2][::-1], q_snapshot.CD[::-1]))
    )
    return g, kicks, panels[0] + panels[1]


@cache
def both(n):
    return q_snapshot.design(*apparatus(), n, min(n, 4))


def panel(n, blocks, which):
    rows = (slice(0, 36), slice(36, 72), slice(None))[which]
    data = both(n)[rows, :]
    return data[:, : 9 * blocks].row_join(data[:, -2:])


def test_exact_onset():
    # A constant shift is a train of kicks. The lag-one contributions
    # vanish at both arrays, lag-two AB vanishes on array 1 as well.
    for n in range(1, 6):
        data = both(n)
        impulses = data[:, :-2]
        train = sum(
            (impulses[:, 9 * j + 1 : 9 * j + 3] for j in range(min(n, 4))),
            sy.zeros(72, 2),
        )
        assert data[:, -2:] == train * sy.diag(4, -4) / 54
    assert both(1)[:, 1:3].is_zero_matrix
    assert both(2)[36:, 1].is_zero_matrix
    assert both(2)[36:, 2] != sy.zeros(36, 1)
    # Entries (rank of kicks, independent signal directions) for each panel
    # and for matched measurements on both panels.
    cases = {
        (3, 3): ((23, 0), (15, 0), (23, 0)),
        (4, 3): ((27, 0), (24, 0), (27, 0)),
        (5, 3): ((27, 2), (27, 1), (27, 2)),
        (6, 3): ((27, 2), (27, 2), (27, 2)),
        (4, 4): ((32, 0), (24, 0), (32, 0)),
        (5, 4): ((36, 0), (33, 0), (36, 0)),
    }
    # For four kicks at visits 6–11, maximal ranks over a prime field
    # already certify maximal ranks over the rationals.
    for n in range(6, 12):
        mat = both(n).to_DM().clear_denoms(convert=True)[1].convert_to(sy.GF(1000003))
        assert mat[:36, :36].rank() == mat[36:, :36].rank() == 36
        assert mat.rank() == 38
    for (n, k), entries in cases.items():
        for j, (rank, extra) in enumerate(entries):
            mat = panel(n, k, j).to_DM()
            assert mat[:, :-2].rank() == rank
            assert mat.rank() == rank + extra
    assert panel(5, 3, 1)[:, :-1].to_DM().rank() == 27


def residual(n, blocks, which):
    """Fit the nuisance to each signal. Clear denominators before solving."""
    mat = panel(n, blocks, which)
    scale = sy.ilcm(*(d.q for d in mat))
    z = (scale * mat).to_DM().convert_to(sy.ZZ)
    a, b = z[:, :-2], z[:, -2:]
    t = a.transpose()
    c, d = (t * a).solve_den(t * b)
    r = b * d - a * c
    assert (t * r).is_zero_matrix
    return r.to_Matrix() / (scale * int(d))


def test_first_robust_separations():
    # Before each successful visit AD and BD have overlapping error boxes.
    for n, k, j in [(5, 3, 2), (6, 3, 1), (7, 3, 1), (6, 4, 2), (7, 4, 2)]:
        assert max(map(abs, residual(n, k, j)[:, 0])) < 2 * EPS
    # At visit eight on array 1, interpolate a closer witness by fixing
    # 28 signed residuals at the same magnitude. Verify all 36 entries.
    m = panel(8, 3, 1)
    signs = "+--+--+-.++-.-++++---.---.+-.-.++..-"
    active = [i for i, ch in enumerate(signs) if ch != "."]
    col = sy.Matrix([1 if signs[i] == "+" else -1 for i in active])
    h = m[active, :-2].row_join(col).inv(method="DM") * m[active, -2]
    assert (
        max(map(abs, m[:, -2] - m[:, :-2] * h[:-1, :])) < sy.Rational(3367, 1000) * EPS
    )

    # Pairwise rejection scores, all four word differences up to sign.
    for n, k, j, floor in [(6, 3, 0, 4089), (9, 3, 1, 12463), (8, 4, 2, 4851)]:
        r = residual(n, k, j)
        a, b = r[:, 0], r[:, 1]
        margin = min(w.dot(w) / sum(map(abs, w)) for w in (a, b, a + b, a - b))
        assert floor * EPS < 1000 * margin < (floor + 1) * EPS
