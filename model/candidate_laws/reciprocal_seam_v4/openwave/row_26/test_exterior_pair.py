"""Full entropy from the retained observer panel and exact gap bounds."""

from itertools import combinations
import json
from flint import arb
import numpy as np

from . import exterior_pair as p


def test_excess_with_and_without_price_change():
    for name, d in p.differences().items():
        gain, price = p.bounds(d)
        if name == "F":
            assert gain - arb(2).log() > arb(230) / 1000
            assert price > arb(12) / 1000
        else:
            assert gain - arb(2).log() > arb(22) / 1000
            assert price == 0
            for u in (p.src.ID, p.src.B):
                assert not np.any(np.einsum("aij,ji->a", p.src.P, u @ d @ u.conj().T))


def test_stationarity_at_equal_mixture():
    # Equal weights on the two disjoint sectors give zero binary slope.
    from flint import ctx

    with ctx.workprec(128):
        t = arb(p.LOW)
        h = -t * t.log() - (1 - t) * (1 - t).log()
        for name, d in p.differences().items():
            gain, price = p.bounds(d)
            slope = (gain + h - arb(2).log()) / (arb(p.HIGH) - t)
            at = 1 / (1 + (-slope).exp())
            if name == "minus_V0":
                assert price == 0
                assert arb(4861) / 100000 < slope < arb(4862) / 100000
                assert arb(51215) / 100000 < at < arb(51216) / 100000
            else:
                assert price > 0
                assert arb(46675) / 100000 < slope < arb(46676) / 100000
            for reference, expected in ((p.HIGH, float(slope)), (float(at), 0)):
                eps = 1e-5
                plus, minus = (
                    p.src.entropy(p.arm(d, reference + x)) for x in (eps, -eps)
                )
                assert abs((plus - minus) / (2 * eps) - expected) < 1e-8


def test_independent_local_reports_and_held_double_sign():
    panel = json.loads(p.OUT.read_text())
    for name, d in p.differences().items():
        pair = panel[name]
        for key, t in (("lo", p.LOW), ("hi", p.HIGH)):
            a = p.arm(d, t)
            assert np.linalg.eigvalsh(a)[0] > 1e-7
            assert abs(pair[key]["exterior_12_equal"] - 0.4) > 0.002
            for site in (2, 3):
                probs = pair[key]["readings"][str(site)]
                y = p.src.recover(site, probs)
                np.testing.assert_allclose(y, a, atol=1e-11, rtol=0)
                assert abs(p.src.entropy(y) - pair[key]["entropy"]) < 1e-10
                double = np.vdot(p.src.P[1] @ p.src.P[3], y)
                assert abs(double - pair[key]["double_odd_B"]) < 1e-11
        assert (
            abs(pair["hi"]["entropy"] - pair["lo"]["entropy"] - pair["change"]) < 1e-10
        )
        assert abs(pair["hi"]["double_odd_B"] - pair["lo"]["double_odd_B"]) > 0.02


def test_shortest_retained_label_readings():
    for name, d in p.differences().items():
        # Exact dyadic effects. Each adaptive branch is a fixed-schedule string.
        stop = 1 if name == "F" else 5
        for phase in (0, 1):
            for length in range(1, stop + 1):
                for times in combinations(range(stop), length):
                    ops = p.src.histories(2, times, phase)
                    assert not np.any(np.einsum("aij,ji->a", ops, d))
        delta = p.arm(d, p.HIGH) - p.arm(d, p.LOW)
        for t, exact, predicted in {
            "F": [(1, 816, 0.00627321736), (5, -6884, -0.05292258372)],
            "minus_V0": [(5, 25 / 4, 0.01302984621)],
        }[name]:
            same = p.src.histories(2, (0, t))[[0, 3]].sum(axis=0)
            assert np.vdot(same, d) == exact
            assert abs(np.vdot(same, delta) - predicted) < 1e-10
