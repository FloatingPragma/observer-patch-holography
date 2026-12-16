"""Enclose the calibrated fringe map using exact source columns and interval gates."""

from itertools import combinations
import json

from flint import acb, acb_mat, arb, arb_mat, ctx

from . import charge_profile as cp, probe_rank
from .test_path_precision import cycle
from ..row_27 import turn_phase


def changes():
    """Exact differences of the plus and minus preparations in word order."""
    src = json.loads(cp.cb.INPUTS.read_text())["directions"]
    order = [tuple(i for i, c in enumerate(w) if c) for w in cp.cb.WORDS]
    keys = list(combinations(range(6), 3))
    ix = [keys.index(k) for k in order]

    def direction(name):
        data = src[name]
        n = data["numerator"]
        return (
            acb_mat([[acb(n[20 * i + j], n[400 + 20 * i + j]) for j in ix] for i in ix])
            / data["denominator"]
        )

    def integer(a):
        assert (a.real == a.real.astype(int)).all() and (
            a.imag == a.imag.astype(int)
        ).all()
        return acb_mat([[acb(int(z.real), int(z.imag)) for z in row] for row in a])

    f = direction("F")
    v, u = map(integer, cp.rn.directions())
    return f / 2048, (direction("W") - f) / 2048, v / 2048, u / 20


def fringes():
    sector, cal, start, pos = cp.guide.open_guide(
        cp.guide.registration()["1235"], [3, 2], [1, 0]
    )
    gates = list(probe_rank.updates(sector))
    x = [[acb(int(a)) for a in row] for row in start.real]
    home = pos[:, 1] == 1

    def select(y, mask):
        return [r if take else [acb(0)] * 20 for r, take in zip(y, mask, strict=True)]

    result = []
    for j, t in [(1, 9), (3, 8)]:
        assert tuple(sorted((2, j))) in cal[(t - 1) % 3]
        ready = select(cycle(x, (gates * 3)[: t - 1]), home)
        at_turn = cycle(ready, [gates[(t - 1) % 3]])
        via = pos[:, j - 1] == 1

        def home_map(mask):
            z = cycle(select(at_turn, mask), (gates * 2)[t % 3 : t % 3 + 3])
            return acb_mat([row for row, ok in zip(z, home, strict=True) if ok])

        result.append(home_map(~via).conjugate().transpose() * home_map(via))
    return result


def test_fringe_rank_and_count_weights():
    with ctx.workprec(192):
        ops, cols = fringes(), changes()
        blank = [op.trace() / 20 for op in ops]
        assert abs(blank[0]) > arb(".009") and abs(blank[1]) > arb(".001")
        z = [
            [(op * c).trace() / base for c in cols]
            for op, base in zip(ops, blank, strict=True)
        ]
        w = arb_mat([[q.real for q in r] for r in z] + [[q.imag for q in r] for r in z])
        assert arb("1.24410e-9") < w.det() < arb("1.24411e-9")
        left, right = (arb_mat([r[i : i + 2] for r in w.tolist()[2:]]) for i in (0, 2))
        assert arb("-.00041336") < right.det() < arb("-.00041335")
        cancel = right.solve(-left)
        for a, b in zip(
            cancel.entries(),
            ["1.65454693", "-.60251642", "-1.08270266", ".36852363"],
            strict=True,
        ):
            assert abs(a - arb(b)) < arb("1e-8")

        receipt = json.loads(turn_phase.OUT.read_text())
        rates = [r for key in ("21", "23") for r in receipt["trials"][key]["joint"]]
        for j, base in enumerate(blank):
            for i in range(8):
                a, b, c, d = [arb(r[i]) for r in rates[4 * j : 4 * j + 4]]
                measured = acb(a - c, d - b) * 5 / 8
                expected = base * (1 + (-1) ** i * z[j][i // 2] / 2)
                assert abs(measured - expected) < arb("1e-14")

        # Invert for c,b,Q. Bound the row sums for absolute error per
        # normalized coordinate, then for error per subtracted raw rate.
        target = arb_mat([[2, 0, 0, 0], [0, 1, 0, 0], [4, 4, 0, 0]]) / 4096
        coeff = target * w.inv()
        for i, (normalized, raw) in enumerate(
            [
                (".677065", "338.577577"),
                ("1.062134", "542.710174"),
                ("5.602661", "2847.995849"),
            ]
        ):
            assert sum(map(abs, coeff.tolist()[i])) < arb(normalized)
            # C=(a-c+i(d-b))*5/8 in the order 0,+1,2,-1 on each edge.
            weights = []
            for j, base in enumerate(blank):
                m = acb(coeff[i, j], -coeff[i, j + 2]) * 5 / (8 * base)
                weights.extend([m.real, m.imag, -m.real, -m.imag])
            assert arb(raw) - arb("1e-6") < sum(map(abs, weights)) < arb(raw)
            for col in range(4):
                delta = [arb(r[2 * col]) - arb(r[2 * col + 1]) for r in rates]
                score = sum(a * b for a, b in zip(weights, delta, strict=True))
                assert abs(score - target[i, col]) < arb("1e-12")
