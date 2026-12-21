"""A return word that separates coherent transport from finite classical memory."""

from copy import deepcopy
from fractions import Fraction
import json
from math import cos, log, sqrt
from pathlib import Path

from mpmath.ctx_iv import MPIntervalContext
import numpy as np

from .. import candidate as law
from ..quantum.instrument import Branch, event, pair_branches
from ..receipts import same
from . import cycle
from .release import touch

RECEIPT = Path(__file__).with_suffix(".json")
STEP = 8


def lone_launch(graph, sign):
    loads = np.ones(20, int)
    loads[0] += sign
    sim = law.ExponentialRepair(loads, *graph)
    sim.hands[:] = cycle.BASIS[4]
    sim.hands[0] = cycle.BASIS[0]
    op = event(sim, (0, 6), int(sign < 0))
    branches, _ = pair_branches(sim, op)
    z = np.kron(*sim.hands[[0, 6]])
    tag = sum(
        float(np.linalg.norm(k @ z) ** 2)
        for word, k in branches.items()
        if len(word) == 4 and word[:2] == (0, 0) and word[-1] == 4
    )
    assert np.all(sim.reserve2 == 38)
    row, answers = sim.compare(op, Branch((0, 0, 2, 4)))
    assert row["outcome"] == "odd" and row["after"]["reserve2"] == [37, 37]
    assert answers[-1]["home"] == 0 and sim.load[6] == 1 + sign
    assert abs(sim.hands[0, 4]) > 1 - 1e-12
    turn = law.pulse(row["port"], row["angle"])
    assert abs(np.vdot(turn[:, 0], sim.hands[6])) > 1 - 1e-12
    return sim, op, tag * law.OFFER_WEIGHTS[0] / 60 / float(touch(sim, {0, 6})), turn


def native(sim, op, word, factors, pair):
    """Use a representative skipped question for each unchanged local filter."""
    trial = deepcopy(sim)
    ready, wait, end = factors
    weight = 1.0
    for symbol in word:
        index = int(symbol == "W")
        row, read = trial.compare(op, Branch((1, index)))
        assert row["outcome"] == "waiting" and row["before"] == row["after"]
        weight *= read[1]["probabilities"][index]
        if pair:
            weight *= wait if index else ready
        else:
            weight *= 13 / 125 * read[0]["probabilities"][1]
    for move in (0, 1):
        step = event(trial, (0, 6), op.choice ^ move)
        row, read = trial.compare(step, Branch((0, 0)))
        assert row["outcome"] == "odd"
        assert (row["before"] != row["after"]) == bool(move)
        weight *= read[1]["probabilities"][0]
        setting = 13 / 165 if pair else 13 / 250
        weight *= setting * read[0]["probabilities"][0]
        assert abs(setting * read[0]["probabilities"][0] - end) < 1e-13, (
            word, pair, move, read[0]["probabilities"][0], end / setting
        )
    assert trial.load[0] == sim.load[6] and trial.load[6] == 1
    assert not np.any(trial.electric)
    assert np.all(trial.reserve2[[0, 6]] == sim.reserve2[[0, 6]] + 1)
    return weight


def bill(p, q, a, n, m, coherent=True):
    """Two positive populations and one real interference term."""
    x, y = p ** (n + 1) * (1 - p) ** m, q ** (n + 1) * (1 - q) ** m
    b = 1 - a
    ground = a * a * x + b * b * y
    if coherent:
        ground += 2 * a * b * sqrt(x * y) * cos((n + 1) / 16)
    return q * (a * x + b * y) + (p - q) * ground


def finite_test(values):
    """Bound the trace test over a relative error box around eight rescaled readings."""
    iv = MPIntervalContext()
    iv.dps = 45
    tolerance = 1e-9
    i = np.add.outer(range(4), range(4))
    center = np.linalg.solve(values[i], -values[4:])
    inverse = np.linalg.inv(values[i])
    # Enclose the residual with the actual approximate inverse held fixed.
    data = np.array([iv.mpf(float(x)) * (1 + iv.mpf([-tolerance, tolerance])) for x in values])
    h = data[i]
    delta = np.eye(4) - inverse @ h
    residual = inverse @ (-data[4:] - h @ center)
    # Compare point upper endpoints. Overlapping intervals are unordered.
    norm = max(sum(abs(x) for x in row).b for row in delta)
    assert norm < 1
    err = max(abs(x).b for x in residual) / (1 - norm)
    c2, c3 = [float(x) + iv.mpf([-1, 1]) * err for x in center[2:]]
    # For four nonnegative states 4 tr(M²) - tr(M)² must be nonnegative.
    gap = 3 * c3**2 - 8 * c2
    upper = int(np.ceil(float(gap.b) * 100))
    assert gap < iv.mpf(upper) / 100 < 0
    return dict(
        stride=STEP,
        relative_error=tolerance,
        recurrence=np.round(center, 6).tolist(),
        gap_upper_hundredths=upper,
        condition_rounded=round(float(np.linalg.cond(values[i]))),
    )


def experiment(graph, sign, pair):
    start = cycle.launch if pair else lone_launch
    sim, op, tagged, turn = start(graph, sign)
    # The sharp tag is exactly e4. Reinsert that recorded ray before long
    # strings of waits can amplify SVD roundoff outside the doublet.
    assert np.linalg.norm(sim.hands[0, :4]) < 1e-13
    sim.hands[0] = cycle.BASIS[4]
    if pair:
        cycle.isolate(sim, op)
    assert Fraction(str(law.OFFER_WEIGHTS[0])) / 30 / touch(sim, {0, 6}) == Fraction(13, 125)
    assert Fraction(str(law.OFFER_WEIGHTS[0])) / 30 / touch(sim, {6}) == Fraction(26, 165)
    p, q = [cycle.binary(sim, ray) for ray in cycle.BASIS[:2]]
    d = cycle.binary(sim, cycle.BASIS[4], 0)
    a = (q - cycle.binary(sim, sim.hands[6])) / (q - p)
    assert 0 < p < q < 1 and 0 < a < 1
    assert abs(a - abs(turn[0, 0]) ** 2) < 1e-13
    end = d * (13 / 165 if pair else 13 / 250)
    ready, wait = (1 - 2 * end, 1.0) if pair else (13 / 125 * (1 - d),) * 2
    factors = ready, wait, end

    def run(n, m, reverse=False):
        word = "R" * n + "W" * m
        if reverse:
            word = word[::-1]
        observed = tagged * native(sim, op, word, factors, pair)
        scale = tagged * end**2 * ready**n * wait**m
        predicted = scale * bill(p, q, a, n, m)
        erased = scale * bill(p, q, a, n, m, False)
        assert observed > 0 and abs(predicted / observed - 1) < 1e-12
        return dict(n=n, m=m, joint=observed, erased=erased)

    rows = [run(i * STEP, 0) for i in range(8)]
    scaled = np.array([row["joint"] / (ready * sqrt(p * q)) ** row["n"] for row in rows])
    slant = log((1 - p) / (1 - q)) / log(q / p)
    mixed = [run(round(slant * m), m) for m in (1, 4, 8)]
    for row in mixed:
        other = run(row["n"], row["m"], reverse=True)
        assert abs(other["joint"] / row["joint"] - 1) < 1e-12
    assert abs(rows[0]["erased"] / rows[0]["joint"] - 1) > 0.001
    return dict(
        sign=sign,
        opening="balanced" if pair else "lone",
        launch=tagged,
        a=a,
        p=p,
        q=q,
        partner=d,
        factors=list(factors),
        balanced_n_per_m=slant,
        readings=rows,
        matched=mixed,
        finite=finite_test(scaled),
    )


def collect():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    assert law.BETA == 1 / 16
    graph = law.graph()
    panels = [experiment(graph, s, pair) for pair in (True, False) for s in (1, -1)]
    for first, second in (panels[:2], panels[2:]):
        for key in ("readings", "matched"):
            for left, right in zip(first[key], second[key], strict=True):
                assert abs(left["joint"] / right["joint"] - 1) < 1e-12
    return dict(panels=panels)


def verify():
    data = collect()
    stored = json.loads(RECEIPT.read_text())
    if not same(data, stored):
        raise ValueError("Return word changed")
    for run, ref in zip(data["panels"], stored["panels"], strict=True):
        for key in ("readings", "matched"):
            for row, target in zip(run[key], ref[key], strict=True):
                for label in ("joint", "erased"):
                    if abs(row[label] / target[label] - 1) > 1e-11:
                        raise ValueError("Rare return probability changed")
    return data


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
