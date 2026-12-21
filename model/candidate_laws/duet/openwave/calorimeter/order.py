"""The next free move after two fully reversed excursions, Duet L0."""

from fractions import Fraction
from math import pi
import numpy as np

from model.candidate_laws.duet import candidate as law
from model.candidate_laws.duet.openwave import loop
from model.candidate_laws.duet.openwave.settled.first import first
from model.candidate_laws.duet.quantum.instrument import Branch, pair_branches

SWEEP = (0, 11, 10, 7, 6, 8, 9, 3, 2, 4, 5, 1)
R = np.exp(-law.BETA * (19 - law.SCORES))


def outer(x):
    return np.outer(x, x.conj())


def excursion(sim, n):
    """Every receiving work and phase outcome on both booked moves."""
    i, j = sorted((1, n))
    initial = np.kron(sim.hands[i], sim.hands[j])
    ops = []
    for a, b in ((1, n), (n, 1)):
        op = loop.move(sim, a, b, 1)
        maps, _ = pair_branches(sim, op)
        ops.append({k[2:]: v for k, v in maps.items() if k[:2] == (0, 0)})
        r, _ = sim.compare(op, Branch((0, 0)))
        assert r["outcome"] == "odd" and r["after"]["reserve2"] == (
            [37, 37] if a == 1 else [38, 38]
        )
    assert r["after"]["electric"] == [0]
    assert [len(d) for d in ops] == [15, 15]
    target = outer(sim.hands[1])
    probs = np.zeros((3, 5, 3, 5))
    for k, u in ops[0].items():
        for h, v in ops[1].items():
            pair = (v @ (u @ initial)).reshape((5, 5))
            if i != 1:
                pair = pair.T
            carried = pair @ pair.conj().T
            p = float(carried.trace().real)
            assert np.max(abs(carried - p * target)) < 1e-14
            probs[k + h] = p
    return probs, r["port"]


def conditional(weights, yes, no):
    v = weights * R**yes * (1 - R) ** no
    return float(v @ R / v.sum())


def arm(order, survey, extra=0, upper=False):
    a = np.ones(20, int)
    a[1] += 1
    a[10] -= 1
    sim = law.ExponentialRepair(a, *law.graph())
    if upper:
        sim.hands[1] = np.eye(5)[4]
    rho = outer(sim.hands[1])
    cut = rho.copy()
    labels = {}
    mass = 1.0
    for n in order:
        probs, port = excursion(sim, n)
        # On each return the link contributes the same block phase.
        # Drop these commuting factors in this separate readiness forecast.
        for q in (19, 18.5):
            ready = np.exp((-0.5 + 1j) * law.BETA * (q - law.SCORES))
            m = law.pulse(port, -pi / 6) @ np.diag(ready)
            rho = m @ rho @ m.conj().T
            cut = m @ cut @ m.conj().T
            cut *= np.equal.outer(law.GROUP, law.GROUP)
        # At the second approval the final single at n has its phase ray.
        # Each participant appears in three faces on a complete survey.
        if survey:
            weights = R**3 * ((1 - R) if n == 0 else R) ** extra
            probs *= abs(law.basis(n).T) ** 2 @ weights
        mass *= float(probs.sum())
        labels[n] = probs / probs.sum()
    initial = abs(law.OPENING) ** 2
    w = rho.diagonal().real.copy()
    assert np.max(abs(w / w.sum() - abs(sim.hands[1]) ** 2)) < 1e-12
    if survey:
        # 17 homes untouched by the excursions, plus the carrier at 1.
        mass *= float(
            (initial @ R**3) ** 15
            * (initial @ R ** (3 + extra)) ** 2
            * (w @ R ** (3 + extra))
            / w.sum()
        )
        assert sorted(SWEEP) == list(range(12))
        last = {1}
        for _ in range(extra):
            op = law.Opportunity("face", 0, 0)
            assert sim.actors(op) == (0, 1, 2, 3, 4)
            r, _ = sim.compare(op, Branch((1, 0, 0, 0, 0)))
            assert r["outcome"] == "waiting" and r["before"] == r["after"]
        for f in SWEEP:
            current = set(sim.actors(law.Opportunity("face", f, 0)))
            assert current & last
            last = current
            r, _ = sim.compare(law.Opportunity("face", f, 0), Branch((0,) * 5))
            assert r["outcome"] == "stable" and r["before"]["electric"] == [0] * 5
        assert {1, 5} <= last
    k = 3 + extra if survey else 0
    p1 = conditional(w, k, 0)
    p5 = conditional(initial, 3 if survey else 0, 0)
    offer = first(sim, {1, 5}, 1, 5, 1)
    assert offer == Fraction(13, 250)
    r, ans = sim.compare(loop.move(sim, 1, 5, 1), Branch((0, 0)))
    assert r["outcome"] == "odd" and r["after"]["load"] == [1, 2]
    assert abs(ans[0]["probabilities"][0] - p1) < 1e-12
    assert abs(ans[1]["probabilities"][0] - p5) < 1e-12
    assert [r["before"]["reserve2"], r["before"]["electric"]] == [[38, 38], [0]]
    result = dict(
        order=order,
        survey=survey,
        extra=extra,
        upper=upper,
        selection=mass,
        p1=p1,
        p5=p5,
        free=float(offer) * p1 * p5,
        dephased=float(offer) * conditional(cut.diagonal().real, k, 0) * p5,
    )
    return result, labels, w / w.sum()


def verify():
    if not __debug__:
        raise RuntimeError("Use assertions")
    for survey, extra in ((False, 0), (True, 0), (True, 3)):
        x, lx, wx = arm((0, 2), survey, extra)
        y, ly, wy = arm((2, 0), survey, extra)
        for n in (0, 2):
            assert np.max(abs(lx[n] - ly[n])) < 1e-12
        assert (y["free"] > x["free"]) == (extra == 0)
        assert y["dephased"] > x["dephased"]
        assert abs(y["free"] - x["free"]) > 1e-7
        u = arm((0, 2), survey, extra, True)[0]
        v = arm((2, 0), survey, extra, True)[0]
        assert abs(u["free"] - v["free"]) < 1e-14
        print(x)
        print(y)
        print(
            "gap", y["free"] - x["free"], "dephased gap", y["dephased"] - x["dephased"]
        )
        # Matched survey readings can also reverse the order.
        for n in (3, 5, 6):
            d = conditional(wy, n, 0) - conditional(wx, n, 0)
            assert (d > 0) == (n <= 5)
            if survey:
                print(n, d)


if __name__ == "__main__":
    verify()
