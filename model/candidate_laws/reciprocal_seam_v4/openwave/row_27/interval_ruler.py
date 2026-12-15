"""Calibrated pair intervals across four cuts of the Level 4 guide."""

import json
from pathlib import Path
from functools import lru_cache
from itertools import combinations

from flint import acb, acb_mat, arb, arb_mat, ctx

from ..row_26 import survey_kernel as s

OUT = Path(__file__).with_suffix(".json")
PAIRS = tuple(combinations(range(6), 2))
B = (0, 2, 4)


@lru_cache(maxsize=1)
def modes():
    """Isolate the same simple roots. Normalize one column of each eigenspace."""
    ref = s.rl.rs.ref
    out = []
    with ctx.workprec(1024):
        for stock, root in s.rl.MODES:
            word = tuple(map(int, stock))
            eye, h, _ = ref.support(word)
            poly = h.charpoly()
            if root == 200000:
                assert poly(2).is_zero() and abs(poly.derivative()(2)) > 0
                val = arb(2)
            else:
                val = ref.isolate(poly, root, rounds=250)
            _, odd, words = ref.signs(word)
            n = len(words)
            # Fix one coordinate to one. An invertible complementary minor
            # enforces the omitted row since h-val is singular.
            for j in range(n):
                m = h - eye * val
                rhs = acb_mat(n, 1)
                for k in range(n):
                    m[j, k] = int(k == j)
                rhs[j, 0] = 1
                try:
                    v = m.solve(rhs)
                except ZeroDivisionError:
                    continue
                break
            else:
                raise ArithmeticError("no nonzero pivot")
            norm = (ref.dag(v) * v)[0, 0].real
            assert norm > 0
            p = [odd(*ij) for ij in PAIRS]
            turns = [eye - acb(1, 1) * odd(j, j + 1) for j in range(5)]
            out.append((v, norm, p, turns))
    return out


@lru_cache(maxsize=None)
def matrix(steps):
    """Odd rates after the indicated turns, beginning at the B cut."""
    with ctx.workprec(192):
        columns = []
        for v, norm, ops, turns in modes():
            for j in steps:
                v = turns[j] * v
            columns.append(
                [(s.rl.rs.ref.dag(v) * p * v)[0, 0].real / norm for p in ops]
            )
        columns.append([arb(1) / 3] * len(PAIRS))
        # Combine before applying the interval-valued calibration.
        chart = arb_mat([s.rl.labels(row) for row in s.rl.columns()])
        take = chart.solve(arb_mat(columns))
        target = arb_mat([s.rl.labels(s.rl.rs.target(s.calibration()[2]))])
        values = (target * take).entries()
        assert all(x > 0 and x < 1 for x in values)
        m = arb_mat(6, 6)
        for (i, j), x in zip(PAIRS, values, strict=True):
            m[i, j] = m[j, i] = x
        return m


def rates():
    return matrix(()), matrix(B + (1,))


def cosine(p, k, z):
    g, dk, dz = [arb_mat(6, 6) for _ in range(3)]
    for i in range(6):
        g[i, i] = 1
    for i, j in PAIRS:
        w = p[i, j] + z
        r = (k * w).sqrt()
        assert r > 0 and r < arb.pi()
        f = -r.sin() / (2 * r)
        for a, b in [(i, j), (j, i)]:
            g[a, b] = r.cos()
            dk[a, b] = f * w
            dz[a, b] = f * k
    return g, dk, dz


def part(g, rows, cols):
    return arb_mat([[g[i, j] for j in cols] for i in rows])


def solve(a, b):
    pre = arb_mat(
        [[a[i, j].mid() for j in range(a.ncols())] for i in range(a.nrows())]
    ).inv()
    return (pre * a).solve(pre * b)


def residual(p, k, z, *, tight=False):
    g, *slopes = cosine(p, k, z)
    ix = range(5)
    v = solve(part(g, ix, ix), -part(g, ix, [5]))
    f = 1 + (part(g, [5], ix) * v)[0, 0]
    v = arb_mat([[x] for x in [*v.entries(), 1]])
    if tight:
        # Exact finite difference of two Schur complements.
        mid = arb_mat([[g[i, j].mid() for j in range(6)] for i in range(6)])
        x = part(mid, ix, ix).solve(-part(mid, ix, [5]))
        y = arb_mat([[r] for r in [*x.entries(), 1]])
        f = 1 + (part(mid, [5], ix) * x)[0, 0] + (y.transpose() * (g - mid) * v)[0, 0]
    return f, [(v.transpose() * q * v)[0, 0] for q in slopes]


def contract(mats, rads=(1e-5, 1e-7)):
    k, z = arb("13.720752770873846"), arb("-.013861693135592297")
    dk, dz = (arb(0, d) for d in rads)
    data = [residual(p, k, z, tight=True) for p in mats]
    jac = arb_mat([residual(p, k + dk, z + dz)[1] for p in mats])
    inv = arb_mat([[x.mid() for x in row] for _, row in data]).inv()
    rem = arb_mat([[1, 0], [0, 1]]) - inv * jac
    step = -inv * arb_mat([[f] for f, _ in data]) + rem * arb_mat([[dk], [dz]])
    return step.entries(), rem


def glue(gs):
    anchors = [0, 3, 4, 5]
    A = part(gs[0], anchors, anchors)
    assert A.det() < 0

    def bord(g, h, i, j, diag):
        b = arb_mat(
            [[A[k, col] for col in range(4)] + [h[j, anchors[k]]] for k in range(4)]
            + [[g[i, w] for w in anchors] + [diag]]
        )
        return b.det() / A.det()

    assert bord(gs[0], gs[0], 1, 2, gs[0][1, 2]) < 0
    assert bord(gs[1], gs[1], 1, 2, gs[1][1, 2]) > 0
    shift = arb_mat(2, 2)
    width = arb_mat(2, 2)
    for i in (1, 2):
        for j in (1, 2):
            shift[i - 1, j - 1] = -bord(*gs, i, j, 0)
            r = bord(gs[0], gs[0], i, i, 1)
            t = bord(gs[1], gs[1], j, j, 1)
            assert r > 0 and t > 0
            width[i - 1, j - 1] = (r * t).sqrt()
    return shift, width


def observations(error):
    mats = [arb_mat(m) for m in rates()]
    for m in mats:
        for i, j in PAIRS:
            m[i, j] = m[j, i] = m[i, j] + arb(0, 2 * error)
    return mats


def fit(error=0):
    with ctx.workprec(160):
        k, z = arb("13.720752770873846"), arb("-.013861693135592297")
        w, rem = contract(observations(error))
        assert abs(w[0]) < arb("1e-5") and abs(w[1]) < arb("1e-7")
        assert max(sum(abs(rem[i, j]) for j in range(2)) for i in range(2)) < arb(".5")
        return k + w[0], z + w[1]


def leading(g):
    """Signs of the first five leading minors, enough for both inertia tests."""
    seq = []
    for n in range(1, 6):
        block = part(g, range(n), range(n))
        det = block.det()
        assert abs(det) > 0
        seq.append(1 if det > 0 else -1)
    return seq


BRACKETS = ((".0045827", ".0045829"), (".0026194", ".0026196"))


def flat():
    with ctx.workprec(160):
        for p, (lo, hi) in zip(rates(), BRACKETS, strict=True):
            for offset, sign in [("0", 1), (lo, 1), (hi, -1)]:
                z = arb(offset)
                g = arb_mat(
                    [
                        [
                            (p[i, 5] + p[j, 5] - p[i, j] + z * (1 + int(i == j))) / 2
                            for j in range(5)
                        ]
                        for i in range(5)
                    ]
                )
                assert leading(g) == [1, 1, 1, -1, sign]


def curved(error=0):
    with ctx.workprec(160):
        k, z = fit(error)
        gs = [cosine(m, k, z)[0] for m in observations(error)]
        for g in gs:
            assert leading(g) == [1, 1, 1, -1, -1]
        shift, width = glue(gs)
        # Choose the first perpendicular coordinate positive on each cut.
        for j in range(2):
            width[1, j] = -width[1, j]
        same = shift + width
        other = shift - width
        arrows = gs[0][1, 2] + gs[1][1, 2] - same[0, 1] - same[1, 0]
        assert same[0, 0] > 1 and same[1, 1] > 1 and arrows > 0
        assert other[0, 0] < 1
        assert same[0, 1] < 1 and other[0, 1] < 1
        return k, z, same, other, arrows


def report():
    flat()
    k, z, same, other, arrows = curved()
    return dict(
        level=4,
        seed=2026120113,
        manifest_sha256=s.m.act.MANIFEST,
        holders=s.m.act.HOLDERS,
        pairs=PAIRS,
        match_scale=10**8,
        matches_before_and_after_12=[
            [round((1 - float(m[i, j])) * 5 * 10**7) for i, j in PAIRS] for m in rates()
        ],
        flat_offset_brackets=BRACKETS,
        local_curvature=round(float(k), 6),
        local_offset=round(float(z), 8),
        old_by_new_11_12_21_22=[
            [round(float(x), 2) for x in m.entries()] for m in (same, other)
        ],
        elapsed_dot_first=round(float(arrows), 2),
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
