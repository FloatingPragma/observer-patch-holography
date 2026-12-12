"""Rectangular work for all three electric labels on the same nine."""

from fractions import Fraction as F
from hashlib import sha256
from itertools import permutations
import json
import sys

import sympy as sp
from . import basis as b

ORDER = list(permutations(sorted(b.TAGS), 2))
EXTRA = ((11, 10, 78), (20, 37, 7), (6, 36, 39))


def ordered(t):
    i, j, k, z = t
    return [((a == i) - (a == j)) * ((c == k) - (c == z)) for a, c in ORDER]


def pivots(layouts, directed):
    entries = [
        (n, t)
        for n in layouts
        for r in (b.menu((b.GROUPS + (EXTRA,))[n]))
        for t in (r, r[2:] + r[:2])
    ]
    entries.sort(key=lambda p: p[1] != b.CONTROL)
    M = sp.Matrix([ordered(t) if directed else b.rect(t) for _, t in entries])
    picked = list(M.T.rref()[1])
    P = M[picked, :]
    assert P.rows == (55 if directed else 27)
    if directed:
        U = sp.Matrix(
            [
                [int(i == a) for i in sorted(b.TAGS)]
                + [int(i == c) for i in sorted(b.TAGS)]
                for a, c in ORDER
            ]
        )
    else:
        U = sp.Matrix([[int(i in e) for i in sorted(b.TAGS)] for e in b.COLUMNS])
    assert U.rank() == P.cols - P.rows and P * U == sp.zeros(P.rows, U.cols)
    cols = list(P.rref()[1])
    T = P[:, cols]
    det = int(T.det())
    lift = T.inv()
    assert abs(det) == (3 if directed and layouts[-1] == 2 else 1)
    assert M[:, cols] * lift * P == M
    assert all(z.is_integer for z in M[:, cols] * lift)
    if abs(det) == 3:
        # Add one full turn to the second pivot. All measurements in the
        # three layouts agree, while another ordered rectangle changes.
        test = sp.Matrix([ordered((6, 7, 10, 20))])
        assert (test[:, cols] * lift)[0, 1] == F(-2, 3)
    vec = ordered if directed else b.rect
    W = sp.Matrix(
        [vec(x + y) for x in b.COLUMNS for y in b.COLUMNS if set(x).isdisjoint(y)]
    )
    L = W[:, cols] * lift
    assert L * P == W and all((det * k).is_integer for k in L)
    gain = max(sum(map(abs, L.row(i))) for i in range(L.rows))
    return dict(
        rank=P.rows,
        gain=str(gain),
        det=det,
        settings=[[n, *t] for n, t in (entries[r] for r in picked)],
    )


def run(mounted=False):
    data, g = b.move.support.source(mounted)
    c = b.move.chart(g, mounted)
    m = b.delivery.Meter(g)
    basic = (b.HERE / "basis.json").read_bytes()
    prior = json.loads(basic)
    assert (
        data["sphere_sha256"] == prior["archive_sha256"]
        and data["level1_manifest_sha256"] == prior["manifest_sha256"]
    )
    for key, val in prior["sha256"].items():
        assert sha256((b.HERE.parent / key).read_bytes()).hexdigest() == val
    controls = b.inputs(g, c, m)
    bounds = []
    for groups in b.GROUPS + (EXTRA,):
        s = sum(groups, ()) + (9,)
        pair = []
        for sector in range(2):
            r = b.delivery.conditioned(g, c, m, controls[0], s, sector, *controls[1:])
            assert r["native_words_per_collar"] == 3888
            pair.append(r["uniform_residual_upper"])
        bounds.append(dict(groups=[list(t) for t in groups], radii=pair))
    R = max(F(v) for item in bounds for v in item["radii"])
    r2 = R**2 / 36
    assert R < F(1, 500)
    M = F(int(m.exact[6, 7] - m.exact[6, 36] - m.exact[10, 7] + m.exact[10, 36]), m.den)
    return dict(
        release=data["release"],
        manifest_sha256=prior["manifest_sha256"],
        archive_sha256=data["sphere_sha256"],
        prior_sha256=sha256(basic).hexdigest(),
        layouts=bounds,
        unit=b.S,
        phase_error_upper=-(-20 * r2 * b.S // 1),
        visibility_lower=int((1 - 8 * r2) * b.S),
        original=dict(
            symmetric=pivots((0, 1, 2), False), ordered=pivots((0, 1, 2), True)
        ),
        alternative=dict(
            symmetric=pivots((0, 1, 3), False), ordered=pivots((0, 1, 3), True)
        ),
        control=dict(
            layout=1,
            pairs=list(b.CONTROL),
            base_phase=round(float(-4 * M / 54), 10),
            fee="1/50",
            phase_shift="-1/300",
            added_phase=round(float(-4 * M / 54 - F(1, 300)), 10),
        ),
    )


if __name__ == "__main__":
    r = run("--archive" in sys.argv)
    dest = b.HERE / "flavours.json"
    if "--write" in sys.argv:
        dest.write_text(json.dumps(r, separators=(",", ":")) + "\n")
    assert r == json.loads(dest.read_bytes())
    print(r["control"], r["phase_error_upper"], r["visibility_lower"])
