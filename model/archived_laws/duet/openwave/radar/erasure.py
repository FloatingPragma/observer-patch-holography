"""Does one moving charge undo one neutral correction on the same contact?"""

from copy import deepcopy
from fractions import Fraction
from itertools import pairwise, product
import json
from math import log

import numpy as np
from scipy.stats import binomtest

from ... import candidate as law
from ...quantum.instrument import Branch, event
from . import bill, relative


def opening(graph, s, t, partner=True, bias=3):
    return bill.sources(graph, (1, s), t, (bias, 1), extra4=16, partner=partner)


def rate(sim, h):
    return float(bill.observed(deepcopy(sim), h))


def face(sim, index):
    who = sim.face_homes[index].index(15)
    sim.compare(law.Opportunity("face", index, who), Branch([0] * 5))
    return rate(sim, 15)


def neutral(sim):
    after = deepcopy(sim)
    r = rate(after, 15)
    a = face(after, 9)
    stable = face(deepcopy(after), 9)
    b = face(after, 5)
    relative.close(stable, a)
    # Independent half-unit transfer into the same upper hand on a fresh copy.
    copy = deepcopy(sim)
    rec, _ = copy.compare(event(copy, (10, 15), 0, "reserve"), Branch([0, 0]))
    assert rec["outcome"] == "transferred" and copy.reserve2[15] == sim.reserve2[15] + 1
    half = rate(copy, 15)
    relative.close(2 * log(r / half), log(r / a) / 5)
    return dict(
        paid_half=half,
        rates=[r, a, b],
        control=face(deepcopy(sim), 5),
        A=log(r / a) / 5,
        bias=log(a / b),
    )


def release(sim, k=0, ray=None):
    # Matched preparation. The last single at 1 and the one at 6 are not needed again.
    out = deepcopy(sim)
    out.hands[11] = law.basis(11)[:, 0] if ray is None else ray
    for _ in range(k):
        rec, _ = out.compare(law.Opportunity("face", 2, 0), Branch([0] * 5))
        assert rec["outcome"] == "stable" and 11 in sim.face_homes[2]
    for h, j in pairwise((11, 16, 6, 0, 1, 5)):
        bit = int((h > j) != (out.load[h] == 0))
        rec, _ = out.compare(event(out, sorted((h, j)), bit), Branch([0, 0, 0, 4]))
        assert rec["outcome"] == "odd" and out.load[h] == 1
    return out


def panel(graph, s, t):
    sim = opening(graph, s, t)
    n = neutral(sim)
    small = neutral(opening(graph, s, t, bias=2))
    assert abs(small["bias"]) < 1e-13 and n["bias"] > 0
    A = n["A"]
    erased = deepcopy(sim)
    face(erased, 9)
    # The other arm asks a moving and a holding question along the axial contact.
    raw = []
    for pre in (sim, erased):
        start = release(pre)
        assert start.mesh.port[event(start, (5, 19), 0).index] == 1
        (h, m), paid = bill.pair(start, 5, 19)
        for bit in (0, 1):
            assert (
                min(start.load_branch(event(start, (5, 19), bit).index, bit)[3:])
                >= law.MINIMUM2
            )
        C = 2 * log(m / h) / A
        relative.close(C, paid)
        raw.append(dict(hold=h, move=m, cost=C))
    relative.close(raw[0]["cost"], -1 if s == t else 3)
    relative.close(raw[1]["cost"], 1)
    # Recheck with a different launch, then use the other, oblique edge.
    alt = release(sim, ray=law.OPENING)
    (h, m), _ = bill.pair(alt, 5, 19)
    relative.close(2 * log(m / h) / A, raw[0]["cost"])
    (h, m), actual = bill.pair(release(sim), 5, 15)
    nonaxial = 2 * log(m / h) / A
    assert abs(nonaxial - actual) > 0.01
    return dict(
        source=s,
        probe=t,
        neutral=n,
        weak=small["bias"],
        prior=raw[0],
        cleared=raw[1],
        oblique_estimate=nonaxial,
        oblique_cost=actual,
    )


def resolution(rows):
    # A conditional power calculation. Each target is an answer on the next question.
    n = 1048576
    rng = np.random.Generator(np.random.PCG64(202612220638))
    report = []
    for row in rows:
        if row["source"] != row["probe"]:
            continue
        r, a, _ = row["neutral"]["rates"]
        values = [r, a, row["prior"]["hold"], row["prior"]["move"]]
        seen = rng.binomial(n, values).tolist()
        intervals = [binomtest(x, n).proportion_ci(1 - 0.01 / 8) for x in seen]

        def bound(i, j):
            return [log(intervals[i][b] / intervals[j][1 - b]) for b in (0, 1)]

        A = bound(0, 1)
        B = bound(3, 2)
        assert A[0] > 0
        residual = [1 + 10 * v / u for u, v in product(A, B)]
        assert min(residual) < 0 < max(residual) < 0.25
        report.append(
            dict(
                sign=row["probe"],
                n=n,
                ready=seen,
                lower=min(residual),
                upper=max(residual),
            )
        )
    return report


def split_control():
    """Even, strictly increasing interpolation through every integer square."""

    def cost(x):
        n = abs(x) // 1
        return n * n + (2 * n + 1) * (abs(x) - n)

    q = Fraction(1, 2)
    # Changing both loads during a split can compensate the fractional edge bill.
    split = [2 * ((1 - q) ** 2 - 1) + cost(q), 2 * q**2 + cost(q)]
    assert split == [-1, 1]
    # Exact averaging on five distinct links.
    edges = law.graph()[0].pair.tolist()
    assert all(sorted(pair) in edges for pair in pairwise((0, 1, 2, 9, 18, 13)))
    loads = [1, 0, -1, 0, 1, 0]
    ledger = []
    for i in (0, 2, 4, 1, 3):
        left, right = loads[i : i + 2]
        flow = (left - right) * q
        assert abs(flow) == q
        debits = [
            2 * ((left - flow) ** 2 - left**2) + cost(flow),
            2 * ((right + flow) ** 2 - right**2) + cost(flow),
        ]
        assert all(x.denominator == 1 for x in debits)
        loads[i : i + 2] = [left - flow, right + flow]
        ledger.append(list(map(int, debits)))
    assert loads == [q, 0, 0, 0, 0, q] and ledger == [[-1, 1]] * 3 + [[0, 0]] * 2
    assert cost(q) == q
    assert cost(1) - cost(0) == 1
    # Intact half-transport under quadratic work needs eighth-unit resolution.
    assert q * q / 2 == Fraction(1, 8)
    return dict(split_halves=ledger, intact_halves=str(cost(q)))


def verify():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    graph = law.graph()
    cases = [panel(graph, s, t) for s, t in product((1, -1), repeat=2)]
    for a, b in zip(cases[:2], cases[2:], strict=True):
        for x, y in zip(a["neutral"]["rates"], b["neutral"]["rates"], strict=True):
            relative.close(x, y)
        assert b["neutral"]["control"] - a["neutral"]["control"] > 0.06

    # Quadratic control with a residual of either sign, including the silent weak bias.
    def payout(n, x):
        return max(0, 2 * abs(n + x) - 5)

    assert [payout(2, x) for x in (-0.25, 0.25)] == [0, 0]
    assert [payout(3, x) for x in (-0.25, 0.25)] == [0.5, 1.5]
    return dict(cases=cases, resolution=resolution(cases), control=split_control())


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
