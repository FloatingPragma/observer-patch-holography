"""Information remaining on listener clocks with one or two mobile reserve halves."""

from collections import Counter
from fractions import Fraction
from itertools import combinations_with_replacement, product
import json
from math import inf, nextafter
from pathlib import Path

from mpmath.ctx_iv import MPIntervalContext
import numpy as np

from .. import candidate as law
from ..quantum.instrument import event, pair_branches
from ..receipts import same
from . import quiet_decay as quiet, two_clocks
from .release import touch

RECEIPT = Path(__file__).with_suffix(".json")
# Bounds for each total of freely moving halves. The higher T tick gap
# applies when the listener has no excess, the lower one otherwise.
QUESTION_GAP = {1: "0.00316", 2: "0.00275"}
TICK_HIGH = {1: "0.00295", 2: "0.00275"}
TICK_LOW = {1: "0.00234", 2: "0.00190"}
TICK_EFFECTIVE = {1: "0.00291", 2: "0.00265"}
FACTORS = {1: ("0.999926", "0.999924"), 2: ("0.999936", "0.999934")}


def edge_bounds(i, j):
    """i counts extra halves at first T site, j at the other T or D site."""
    m = max(1, i + j)
    return {
        name: (TICK_LOW if i else TICK_HIGH)[m]
        if name in ("TT_tick", "TD_tick")
        else QUESTION_GAP[m]
        for name in quiet.GAPS
    }


def hand_checks(iv, sim):
    blocks = [quiet.port_blocks(iv, n) for n in range(3)]
    gaps, certificates = {}, {}
    for i, j in product(range(3), repeat=2):
        if i + j > 2:
            continue
        price = f"{6 + i},{6 + j}"
        bounds = edge_bounds(i, j)
        gaps[price] = quiet.native_gaps(sim, extra=(i, j), bounds=bounds)
        certificates[price] = {
            name: quiet.certificate(
                iv, name, *blocks[i], peer=blocks[j][1], d_extra=j, bounds=bounds
            )
            for name in bounds
        }
    return gaps, certificates


def placement_checks(graph):
    """Integer checks of the L0 polynomial, connectivity and the two-walker lift."""
    mesh, incidence, _ = graph
    lap = np.asarray(incidence @ incidence.T, dtype=object)
    unit = np.eye(20, dtype=object)
    assert not (
        lap
        @ (lap - 2 * unit)
        @ (lap - 3 * unit)
        @ (lap - 5 * unit)
        @ (lap @ lap - 6 * lap + 4 * unit)
    ).any()
    neighbors = [set(np.flatnonzero(row == -1)) for row in lap]
    assert all(len(sites) == 3 for sites in neighbors)
    assert all(b in neighbors[a] for a, b in mesh.pair)
    seen = {0}
    for _ in range(19):
        seen |= set.union(*(neighbors[i] for i in seen))
    assert len(seen) == 20
    placements = list(combinations_with_replacement(range(20), 2))
    assert len(placements) == 210
    lift = Counter()
    for i, j in product(range(20), repeat=2):
        x = tuple(sorted((i, j)))
        for k in neighbors[i]:
            lift[x, tuple(sorted((k, j)))] += 1
        for k in neighbors[j]:
            lift[x, tuple(sorted((i, k)))] += 1
    assert set(lift.values()) == {2}
    assert set(lift) == {
        (x, tuple(sorted((k, x[1 - axis]))))
        for x in placements
        for axis in (0, 1)
        for k in neighbors[x[axis]]
    }
    return dict(one=20, two=len(placements), two_edges=len(lift) // 2)


def reserve_checks(graph):
    """Both-ready maps on a representative edge for both donors and all divisions."""
    assert law.OFFER_WEIGHTS[2] == 0.1
    sim = law.ExponentialRepair(np.ones(20, int), *graph)
    sim.reserve2.fill(6)
    summaries = []
    for total in (1, 2):
        counts = np.zeros((1 + total, 1 + total), int)
        common = None
        for i, donor in product(range(total + 1), (0, 1)):
            sim.reserve2[[0, 6]] = [6 + i, 6 + total - i]
            sim.energy2 = sim.total()
            op = event(sim, (0, 6), donor, "reserve")
            branches, row = pair_branches(sim, op)
            j = max(0, min(total, i + 2 * donor - 1))
            counts[i, j] += 1
            assert row["after"]["reserve2"] == [6 + j, 6 + total - j]
            assert row["outcome"] == ("transferred" if i != j else "empty_reserve")
            a = branches[0, 0]
            if common is None:
                common = a
            quiet.check(common, a)
            quiet.check(a, np.diag(np.diag(a)))
            quiet.check(min(abs(np.diag(a)) ** 2), np.exp(-(6 + total / 2) / 16))
        # counts = 2 P. The nonconstant eigenvalues of P are 0 or +/- 1/2.
        assert (counts == counts.T).all() and (counts.sum(0) == 2).all()
        if total == 1:
            assert (counts == 1).all()
        else:
            assert (counts @ counts == np.eye(3, dtype=int) + 1).all()
        summaries.append(counts.tolist())
    return summaries


def upper(x):
    return nextafter(float(x.b), inf)


def lower(x):
    return nextafter(float(x.a), -inf)


def inverse_bound(iv):
    """A sufficient Frobenius norm bound for invertibility on both marked clocks."""
    beta = iv.mpf(1) / 16
    assert iv.exp(-4 * beta) > iv.mpf("0.77")
    assert iv.exp(-2 * beta) < iv.mpf("0.89")
    assert iv.exp(((3 + iv.sqrt(5)) / 2 - 4) * beta) > iv.mpf("0.90")
    passive = beta + beta**2 * (iv.mpf(100) / 77 + iv.mpf(100) / 11) / 8
    assert passive < iv.mpf("0.07") and iv.mpf("0.23") ** 2 + beta**2 < iv.mpf("0.25") ** 2
    ratio = Fraction(11, 80)
    distance = Fraction(53, 100) + (Fraction(65, 2000) + Fraction(2, 100)) / ratio
    assert distance < Fraction(912, 1000)
    return dict(distance_below=0.912, one_half_three_T=20 * 9**3, two_halves_four_T=210 * 9**4)


def factors(iv, m):
    """Costs per proposal are only used inside the local-clock inequality."""
    beta = iv.mpf(1) / 16
    d = iv.exp(((3 + iv.sqrt(5)) / 2 - 3) * beta)
    b1 = iv.exp(-beta) / (1 + 2 * iv.exp(-beta))
    c = ((13 - iv.sqrt(5)) / 18 - b1) / (1 - b1)
    rate = iv.mpf(11) / 80
    hand = iv.mpf(13) / 600 * (1 - abs(c)) / 2
    gap = (3 - iv.sqrt(5)) / m
    w = gap * iv.exp(-(6 + iv.mpf(m) / 2) * beta) / (600 * m)
    gq = iv.mpf(QUESTION_GAP[m])
    gt = iv.mpf(TICK_EFFECTIVE[m])
    high, low = iv.mpf(TICK_HIGH[m]), iv.mpf(TICK_LOW[m])
    loaded = iv.mpf(m) / (19 + m)
    assert w > hand * gq and high > gt and gt > low
    assert QUESTION_GAP[m] == TICK_HIGH[m] or gq > high
    tiny = w + hand * (low - gt)
    large = w + hand * (high - gt)
    assert tiny > 0
    test = w * (loaded / tiny + (1 - loaded) / large)
    assert test < 1
    question, tick = map(iv.mpf, FACTORS[m])
    assert 1 / iv.sqrt(1 + hand * gq / rate) < question
    assert 1 / iv.sqrt(1 + hand * gq / (rate * d)) < tick
    assert 1 / iv.sqrt(1 + hand * gt * iv.exp(2 * beta) / rate) < tick
    return dict(
        question_factor=float(FACTORS[m][0]),
        tick_factor=float(FACTORS[m][1]),
        position_gap=lower(gap),
        position_cost=lower(w),
        tick_average_check=upper(test),
    )


def launch(iv, m, sites):
    """A bound uniform over initial placement and correlations with triplet hands."""
    b = iv.exp(-iv.mpf(1) / 16)
    b1 = b / (1 + 2 * b)
    placements = 20 if m == 1 else 210
    result = {}
    for clock, factor in zip(("questions", "ticks"), FACTORS[m], strict=True):
        ratio = iv.exp(iv.mpf(m) / 32) if clock == "ticks" else 1
        prefactor = iv.sqrt(placements * ratio / (2 * b1**sites))
        result[clock] = dict(prefactor=upper(prefactor))
        for n in (600000, 800000, 1200000):
            result[clock][f"at_{n}"] = upper(prefactor * iv.mpf(factor) ** n)
    return result


def stationary(graph, m):
    """Stationary probability of a half moving in ONE direction on a named edge."""
    t = np.exp(-1 / 32)
    u = dict(T=3 * t**6 / (1 + 2 * t**2), D=np.exp((law.GAMMA - 3) / 16))
    r = 11 / 80
    # Enumerate unordered placements to check the bias at h, the donor and its peer.
    x = list(combinations_with_replacement(range(20), m))
    counts = np.array([(a.count(0), a.count(6)) for a in x])
    chi = np.mean(t ** counts[:, 0])
    w = np.mean((counts[:, 0] > 0) * t ** counts.sum(axis=1))
    quiet.check(w, np.mean((counts[:, 1] > 0) * t ** counts.sum(axis=1)))
    if m == 1:
        quiet.check([chi, w], [(19 + t) / 20, t / 20])
    else:
        quiet.check([chi, w], [(190 + 19 * t + t**2) / 210, (18 * t + 2 * t**2) / 210])
    result = {}
    for h, j in product("TD", repeat=2):
        per_proposal = w * u[h] * u[j] / 600
        result[h + j] = dict(
            questions=float(per_proposal / r),
            ticks=float(per_proposal / (r * chi * u[h])),
        )
    # Check the specific comparison edges on the native graph.
    assert all([a, b] in graph[0].pair.tolist() for a, b in ((0, 4), (0, 6), (1, 2), (1, 5)))
    return result


def cancellation(graph, rates):
    """R and F_j from TWO_CLOCKS. Sum every detector outcome of the strict offer."""
    strict = two_clocks.strict(graph)
    sim = two_clocks.opening(graph, 4)
    match = Fraction(50, 67) * Fraction(26, 165)
    for h in (2, 5):
        f = touch(sim, {0, 1}) / touch(sim, {0, 1, h}) * two_clocks.LOAD / touch(sim, {h})
        assert f == match
    result = {}
    for clock in ("questions", "ticks"):
        t, d = rates["TT"][clock], rates["TD"][clock]
        values = [float(t + (d - t) * a["upper"]) for a in strict["arms"]]
        diff = values[0] - values[1]
        quiet.check(diff, (d - t) * np.sqrt(3) / 4)
        assert diff > 4.6e-5
        result[clock] = dict(
            e4=values[0],
            e3=values[1],
            contrast=diff,
            per_opening=diff * strict["chance"] * float(match),
        )
    return result


def collect():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    graph = law.graph()
    sim = law.ExponentialRepair(np.ones(20, int), *graph)
    sim.reserve2.fill(law.MINIMUM2)
    sim.energy2 = sim.total()
    quiet.floor_checks(sim)
    iv = MPIntervalContext()
    iv.dps = 34
    local, certs = hand_checks(iv, sim)
    one, two = factors(iv, 1), factors(iv, 2)
    one["launch"] = dict(three_T=launch(iv, 1, 3), all_T=launch(iv, 1, 20))
    two["launch"] = dict(strict_four_T=launch(iv, 2, 4), all_T=launch(iv, 2, 20))
    for clock in ("questions", "ticks"):
        assert one["launch"]["three_T"][clock]["prefactor"] < 18
        assert two["launch"]["strict_four_T"][clock]["at_600000"] < 1e-14
    one["stationary"] = stationary(graph, 1)
    two["stationary"] = stationary(graph, 2)
    two["cancellation"] = cancellation(graph, two["stationary"])
    return dict(
        **one,
        two_halves=two,
        placement_checks=placement_checks(graph),
        donor_counts=reserve_checks(graph),
        invertibility=inverse_bound(iv),
        local_gaps=local,
        certificates=certs,
    )


def verify():
    result = collect()
    if not same(result, json.loads(RECEIPT.read_text())):
        raise ValueError("Paid decay calculation changed")
    return result


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
