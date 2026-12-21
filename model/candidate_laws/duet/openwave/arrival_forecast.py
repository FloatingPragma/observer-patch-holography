"""From two sets of refused comparisons to a later actual arrival at 8."""

from copy import deepcopy
from fractions import Fraction as F
from itertools import product
import json
from math import exp
from pathlib import Path

import numpy as np

from .. import candidate as law
from ..quantum.instrument import Branch, event
from ..receipts import same
from . import circuit_clock as clock, sectors

RECEIPT = Path(__file__).with_suffix(".json")


def contact(sim, pair, cost2):
    """Check both ready branches and both wait controls, including held loads."""
    i, j = pair
    funded = cost2 == 7
    ready = clock.tick(sim, i)
    for choice, u, v in product(range(2), repeat=3):
        copy = deepcopy(sim)
        op = event(copy, pair, choice)
        rec, ans = copy.compare(op, Branch((u, v)))
        before, after = rec["before"], rec["after"]
        assert before["load"] == [0, 1] and before["electric"] == [0]
        assert before["reserve2"] == [cost2, cost2]
        assert ans[0]["home"] == i and ans[1]["home"] == j
        clock.check(
            [a["probabilities"][0] for a in ans[:2]], [ready, clock.tick(sim, j)]
        )
        if u or v:
            assert rec["outcome"] == "waiting" and after == before
        elif not funded:
            assert rec["outcome"] == "insufficient_reserve" and after == before
        elif not choice:
            assert rec["outcome"] == "odd" and after == before and len(ans) == 2
        else:
            assert rec["outcome"] == "odd"
            assert after == {"load": [1, 0], "reserve2": [6, 6], "electric": [1]}
            assert ans[2]["kind"] == "work" and ans[2]["home"] == i
            assert ans[3]["kind"] == "phase" and ans[3]["home"] == i
    return ready


def replay(graph, sector):
    """One supported order for both blocked tests, marker and funded test."""
    ray = law.OPENING.copy()
    if sector == "T":
        ray[3:] = 0
    else:
        assert sector == "D"
        ray[:3] = 0
    sim = clock.opening(graph, ray / np.linalg.norm(ray), listeners=False)
    clock.visit(sim, event(sim, (0, 1), 0), False)
    probes = []
    for s, pair in zip("+-", ((0, 6), (4, 7)), strict=True):
        slots = clock.circuit(deepcopy(sim), s, False)["steps"]
        for k, step in enumerate(slots):
            rec, _ = clock.visit(sim, law.Opportunity(*step), False)
            if k == 8:
                assert rec["outcome"] == "released" and step == ["face", 0, 3]
                probes.append(contact(sim, pair, 6))
                clock.visit(sim, event(sim, pair, 1), False)
        assert slots[-1] == ["face", 0, 0]
    clock.visit(sim, event(sim, (3, 8), 0, "reserve"), False)
    arrive = contact(sim, (3, 8), 7)
    for p, q in zip(probes + [arrive], [3, 3, 3.5], strict=True):
        if sector == "D":
            clock.check(p, exp((law.GAMMA - q) / 16))
        else:
            assert exp(-q / 16) - 1e-13 <= p <= exp((1 - q) / 16) + 1e-13
    return dict(sector=sector, blocked=probes, arrival=arrive)


def forecast(n, k):
    """Rational bounds for dependent trials. Never multiply the two error tails."""
    alpha = sectors.above(n, k, 883)
    beta = 1 - sectors.above(n, k, 976)
    # Equal prior. At least 1 - twice the error mass on the right label.
    t_given_dd = alpha / (1 - 2 * beta + alpha)
    d_given_tt = beta / (1 - 2 * alpha + beta)
    assert 0 < t_given_dd < 1 and 0 < d_given_tt < 1

    # Outward rationals for the new price. Monotonicity and alternating Taylor.
    def lower(x):
        return 1 - x + x**2 / 2 - x**3 / 6

    assert F(2236, 1000) ** 2 < 5
    dl = lower((F(7, 2) - F(2618, 1000)) / 16)
    tl = lower(F(7, 32))
    y = F(5, 32)
    tu = lower(y) + y**4 / 24
    dd = dl - t_given_dd * (dl - tl)
    tt = tu + d_given_tt * (1 - tu)
    assert dd > F(946, 1000) and tt < F(856, 1000)
    # Use every first funded question, even if 8 waits. The score is
    # arrival minus 0.9 times 8's own ready bit, with range [-0.9, 0.1].
    c = F(9, 10)
    assert tl > F(4, 5) and tu < c < dl
    score_dd = (1 - t_given_dd) * tl * (dl - c) + t_given_dd * (tl - c)
    score_tt = (1 - d_given_tt) * tl * (tu - c) + d_given_tt * (1 - c)
    assert score_dd > F(36, 1000) and score_tt < -F(35, 1000)

    # Include raw questions declined by the two listeners up to their cuts.
    assert lower(F(6, 16)) > F(68, 100)
    raw = 17 * n // 10
    tail = sectors.above(raw, raw - n + 1, 320)
    class_lower = (1 - 2 * max(alpha, beta)) / 2
    both = 2 * tail / class_lower
    assert both < (F(33, 10**16) if n == 1000 else F(22, 10**6))
    return dict(
        questions=n,
        threshold=k,
        false_D=float(alpha),
        false_T=float(beta),
        disagreement=float(alpha + beta),
        T_given_DD=float(t_given_dd),
        D_given_TT=float(d_given_tt),
        DD_lower=float(dd),
        TT_upper=float(tt),
        gap_lower=float(dd - tt),
        first_score_DD_lower=float(score_dd),
        first_score_TT_upper=float(score_tt),
        raw_questions_per_panel=raw,
        either_panel_exceeds_given_agreement_label=float(both),
        twelve_listener_waits_upper=float(F(1, 5) ** 12),
    )


def collect():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    graph = law.graph()
    np.testing.assert_allclose(
        abs(law.OPENING[:3]) @ abs(law.OPENING[:3]), 0.5, atol=1e-13, rtol=0
    )
    assert law.MINIMUM2 == 6 and law.BETA == 1 / 16
    # p_T <= exp(-1/8), p_D >= exp(-.382/16) at price 3.
    x = F(382, 16000)
    assert 1 - F(1, 8) + F(1, 128) < F(883, 1000)
    assert 1 - x + x**2 / 2 - x**3 / 6 > F(976, 1000)
    frozen = forecast(1000, 941)
    assert max(frozen["T_given_DD"], frozen["D_given_TT"]) < 3.51e-10
    return dict(
        primary=frozen,
        shorter=forecast(300, 283),
        contacts=[replay(graph, s) for s in ("T", "D")],
    )


def verify():
    data = collect()
    if not same(data, json.loads(RECEIPT.read_text())):
        raise ValueError("Arrival prediction changed")
    return data


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
