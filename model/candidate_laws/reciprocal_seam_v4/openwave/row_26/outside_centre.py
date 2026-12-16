"""How much of an interior sign report can the two exterior pairs recover?"""

from itertools import product
import json
from math import isqrt
from functools import cache
from pathlib import Path

from flint import fmpz_mat
import numpy as np

from . import four_words as fw, exterior_bins as shared
from . import exterior_pair as pair

n = fw.live.n
OUT = Path(__file__).with_suffix(".json")


def branches():
    # Each B turn is scalar after its sign was recorded. Include all five
    # branch projectors in time order and drop only that scalar phase.
    ops = []
    for bits in product(range(2), repeat=5):
        k = n.ID
        for i, bit in zip(fw.live.ORDER, bits, strict=True):
            k = (n.P[i] if bit else n.ID - n.P[i]) @ k
        ops.append(k)
    k = np.stack(ops)
    assert np.array_equal(k.transpose(0, 2, 1).conj() @ k, fw.live.panel())
    return k


def trace_inside(t):
    """Exterior order 1256, with 34 traced even on the off-diagonals."""
    out = np.zeros((16, 16), complex)
    inner = [w[2:4] for w in n.WORDS]
    outer = [sum((a // 4) << j for j, a in enumerate(w[:2] + w[4:])) for w in n.WORDS]
    for i, j in product(range(20), repeat=2):
        if inner[i] == inner[j]:
            out[outer[i], outer[j]] += t[i, j]
    return out


def reduce_bins(k):
    outputs = k @ k.transpose(0, 2, 1).conj()
    partial = [trace_inside(outputs[list(g)].sum(axis=0)) for g in fw.BINS]
    blocks = []
    for x in partial:
        raw = 1024 * x
        assert np.array_equal(raw, np.rint(raw.real)) and np.array_equal(raw, raw.T)
        blocks.append(fmpz_mat(raw.real.astype(int).tolist()))
    return blocks


def trace(m):
    return sum(m[i, i] for i in range(m.nrows()))


def certificate(k):
    blocks = reduce_bins(k)
    assert [int(trace(x)) for x in blocks] == [10240, 5120, 2560, 2560]
    a, _, c, d = blocks
    # Divide by 25600 to get rho2 + rho3 - (6/5) rho0.
    m = 10 * (c + d) - 3 * a
    coeff = (-m).charpoly().coeffs()
    assert min(coeff) >= 0 and m.rank() < a.rank()
    assert a.rank() == (a + c + d).rank() == 14
    return dict(
        ranks=[x.rank() for x in blocks],
        rank_bound=m.rank(),
        coefficients=[str(x) for x in coeff],
    )


def instrument(k, end):
    """Effects for equality and odd sign at either end, plus total count."""
    p = n.P[end]
    equal = np.diag([int(w[end] == w[end + 1]) for w in n.WORDS])
    two = np.diag([int(sum(w[:2] + w[4:]) == 8) for w in n.WORDS])
    assert not np.any(equal @ p)

    def start(effect):
        return np.sum(k.transpose(0, 2, 1).conj() @ effect @ k, axis=0)

    effects = np.stack([start(e) for e in (equal, p, two)])
    assert np.array_equal(np.trace(effects, axis1=1, axis2=2), [8, 6, 12])
    rows = fw.live.c.exact_rows
    c, b = rows([n.P[2]]), rows([n.P[1]])
    e, o, r = [rows([y]) for y in effects]
    assert 2 * e == 8 * c - 5 * b and 4 * o == 13 * b - 20 * c and r == c - b
    assert 53 * e + 42 * o == rows([n.Q])
    assert 7 * rows([n.Q]) == -24 * o - 106 * r
    return effects


def measured(effects):
    result = {}
    for name, d in pair.differences().items():
        a, b = [pair.arm(d, t) for t in (pair.LOW, pair.HIGH)]
        values = np.einsum("aij,ji->a", effects, b - a).real
        assert abs(53 * values[0] + 42 * values[1] - float(pair.bounds(d)[1])) < 1e-10
        result[name] = [round(float(z), 12) for z in values]
    return result


@cache
def upper(coefficients):
    """Upper bound on sum of positive roots, in input units times SCALE."""
    from flint import fmpz_poly

    total = 0
    for f, count in fmpz_poly(list(coefficients)).factor()[1]:
        if f.degree() == 1:
            assert f[1] == 1
            z = max(0, -int(f[0])) * SCALE
        else:
            assert f.degree() == 2 and f[2] == 1
            a, b = int(f[1]), int(f[0])
            if b >= 0:
                z = max(0, -a) * SCALE
            else:
                # Opposite signs. Round the positive root up.
                z = ((-a) * SCALE + isqrt((a * a - 4 * b) * SCALE * SCALE)) // 2 + 1
        total += count * z
    return total


SCALE = 10**9


def positive(m):
    assert np.array_equal(m, m.T)
    return upper(tuple(int(v) for v in fmpz_mat(m.tolist()).charpoly().coeffs()))


def all_rules(k):
    r = np.stack([trace_inside(g @ g.conj().T) for g in k]) * 1024
    assert np.array_equal(r, np.rint(r.real))
    t = r.real.astype(np.int64)
    # Exterior results 23,45,12,56 kept. Just the third site's 34 result
    # is inaccessible. Each history leaves one binary decision.
    err = {
        i: int(np.trace(t[i])) * SCALE - positive(t[i] - t[i + 2])
        for i in range(32)
        if not i & 2
    }
    assert min(err.values()) > 0
    seen = set()
    risk = {}
    maximum = 0
    for g, h in shared.pairs():
        assert (g, h) not in seen
        seen.add((g, h))
        if g not in risk:
            risk[g] = sum(v for i, v in err.items() if (i in g) != ((i + 2) in g))
        # Only the terminal exterior, with its two retained A signs.
        m = t[list(g)].sum(axis=0) - 4 * t[list(h)].sum(axis=0)
        maximum = max(positive(m), maximum)
    assert len(seen) == 10080 and len(risk) == 532
    assert 80 * maximum == 31 * 10240 * SCALE
    assert min(risk.values()) * 100000000 > 12241116 * 20480 * SCALE
    return dict(
        classes=len(risk),
        pairs=len(seen),
        terminal_upper="31/80",
        risk_denominator=20480 * SCALE,
        risk_lower_numerator=min(risk.values()),
        first_rule=risk[fw.BINS[0]],
        shared_rule=risk[shared.BINS[0]],
        by_prefix={str(i): v for i, v in err.items()},
    )


def receipt():
    k = branches()
    left, right = [instrument(k, i) for i in (0, 4)]
    return dict(
        source="four_words.json",
        support=certificate(k),
        all_rules=all_rules(k),
        rates=["equal", "odd", "two outside uppers"],
        left=measured(left),
        right=measured(right),
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(receipt(), indent=2) + "\n")
