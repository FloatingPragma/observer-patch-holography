"""Three weak location bits and six colour answers at the packed stop."""

from functools import cache
from itertools import combinations, product
import json
from pathlib import Path

from flint import acb, acb_mat, arb, ctx

from . import verify_packed_phase as proof

OUT = Path(__file__).with_suffix(".json")
BITS = list(product((0, 1), repeat=3))
LABELS = {"C": 1, ".": 0, "D": -3, "U": 0}


def adjoint(x):
    return x.conjugate().transpose()


def accepted(side):
    weak = "UDD" if side == "N" else "DUU"
    for bits in BITS:
        w = list("CC..CCC....C")
        for i, k in enumerate((2, 7, 9)):
            w[k + bits[i]] = weak[i]
        yield "".join(w)


def terminal(spec, side, swaps):
    """Backward amplitude recursion restricted to reachable words."""
    start = "." + spec["words"][side] + ".."
    layers = spec["guide"]["layers"]
    initial = acb_mat([[1], [0], [0], [0], [0]])
    zero = acb_mat(5, 1)
    eye = acb_mat([[int(i == j) for j in range(5)] for i in range(5)])
    signed = [(eye + acb(0, 1) * s) / acb(1, 1) for s in swaps]

    def mate(w, k):
        return w[:k] + w[k + 1] + w[k] + w[k + 2 :]

    steps, reach = [], [{start}]
    for layer in layers * 2 + layers[:1]:
        steps.append(tuple(i for i in range(11) if i not in layer))
        reach.append(reach[-1])
        for k in layer:
            steps.append(k)
            reach.append(reach[-1] | {mate(w, k) for w in reach[-1]})

    @cache
    def phase(n):
        return acb(0, -arb(n) / 108).exp()

    @cache
    def column(e, f):
        return proof.coefficients(e, f)

    @cache
    def amplitude(t, w):
        if w not in reach[t]:
            return zero
        if t == 0:
            return initial
        k = steps[t - 1]
        a = amplitude(t - 1, w)

        def cut(i):
            return spec["entering"][side] + sum(LABELS[c] for c in w[: i + 1])

        if isinstance(k, tuple):
            return phase(sum(cut(j) ** 2 for j in k)) * a
        e = cut(k)
        if w[k] == w[k + 1]:
            if w[k] == "C":
                a = signed[w[:k].count("C")] * a
            return phase(e**2) * a
        # Off-diagonal amplitudes are equal for the two orders.
        stay, cross = column(e, e + LABELS[w[k + 1]] - LABELS[w[k]])
        return stay * a + cross * amplitude(t - 1, mate(w, k))

    vectors = [amplitude(len(steps), w) for w in accepted(side)]
    return acb_mat([[x[i, 0] for x in vectors] for i in range(5)])


def purities(weak):
    for mask in range(1, 8):

        def same(i, j, mask=mask):
            return all(i[k] == j[k] for k in range(3) if mask & (1 << k))

        # Trace out the unselected bits, then sum squared moduli.
        reduced = {}
        ids = [k for k in range(3) if mask & (1 << k)]
        for i, a in enumerate(BITS):
            for j, b in enumerate(BITS):
                if same(a, b, 7 - mask):
                    key = tuple((a[k], b[k]) for k in ids)
                    reduced[key] = reduced.get(key, acb(0)) + weak[i, j]
        yield sum(abs(z) ** 2 for z in reduced.values())


def analyse(spec, side):
    metric, swaps = proof.colour()
    y = terminal(spec, side, swaps)
    g = adjoint(y) * metric * y
    p = sum(g[i, i].real for i in range(8))
    assert p > arb(".00716" if side == "N" else ".00982")
    weak = g.transpose() / p
    pur = list(purities(weak))
    assert max(pur) < arb(".973") < arb(".987") ** 2
    overlaps = []
    for i, j in combinations(range(1, 6), 2):
        d = acb_mat([[1], [0], [0], [0], [0]])
        for k in (*range(2, j), *range(1, i)):
            d = swaps[k] * d
        overlaps.append(
            sum(abs(a) ** 2 for a in (adjoint(d) * metric * y).entries()) / p
        )
    assert max(overlaps) < arb(".59")
    # Same coarse hit record on both controls. Copy just the two B addresses.
    dephased = sum(
        weak[i, i].real * weak[j, j].real
        for i in range(8)
        for j in range(8)
        if BITS[i][1:] == BITS[j][1:]
    )
    product_hit = sum((weak * weak * weak)[i, i].real for i in range(8))
    x = [sum(weak[i, i ^ mask].real for i in range(8)) for mask in (4, 2, 1)]
    col = adjoint(y) * metric * swaps[3] * y / p
    s = sum(col[i, i].real for i in range(8))
    xs = sum(col[i, i ^ 4].real for i in range(8))
    debit = p * arb.pi() / 4 * (x[1] + x[2])
    assert debit > arb(".0045" if side == "N" else ".0023")
    report = dict(
        hit=p,
        copied_fidelity=dephased,
        product_fidelity=product_hit,
        left_exchange=x[0],
        middle_exchange=x[1],
        right_exchange=x[2],
        colour_45=s,
        joint_sign=xs,
        independent_sign=x[0] * s,
        copy_gain_per_launch=debit,
    )
    f = proof.centre
    return dict(
        weak_purity=[f(z) for z in pur],
        determinant_weight=[f(z) for z in overlaps],
        readings={k: f(z) for k, z in report.items()},
        columns=[[[f(z.real), f(z.imag)] for z in row] for row in y.tolist()],
    )


def receipt():
    spec = proof.inputs()
    with ctx.workprec(144):
        return dict(
            guide=spec["guide"],
            scale=proof.UNIT,
            stop=9,
            placement=1,
            data={side: analyse(spec, side) for side in ("N", "P")},
        )


if __name__ == "__main__":
    print(json.dumps(receipt(), indent=2))
