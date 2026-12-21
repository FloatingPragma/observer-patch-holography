"""Reversible sign separation and a neutral return on the traveller's own clock."""

from copy import deepcopy
import json
from pathlib import Path

import numpy as np

from .. import candidate as duet
from ..quantum.instrument import Branch, event
from ..receipts import same
from .release import touch

RECEIPT = Path(__file__).with_suffix(".json")
ANCHOR = 6
ROUTE = (0, 1, 2, 9, 18)


def preparation(graph, k, sign):
    loads = np.ones(20, int)
    loads[0], loads[ANCHOR] = 1 + sign, 1 - sign
    law = duet.ExponentialRepair(loads, *graph)
    law.hands[:] = np.eye(5)[4]
    law.reserve2[:] = duet.MINIMUM2
    law.reserve2[0] += k + 1
    law.reserve2[list(ROUTE[1 : k + 1])] += 1
    law.energy2 = law.total()
    return law


def branch(law, op, indices):
    record, reports = law.compare(op, Branch(indices))
    assert len(reports) == len(indices)
    chance = np.prod(
        [r["probabilities"][i] for r, i in zip(reports, indices, strict=True)]
    )
    assert chance > 0
    return record, float(chance)


def charged_move(law, source, target, paid):
    pair = tuple(sorted((source, target)))
    bit = int((target == pair[0]) == (law.load[source] == 2))
    op = event(law, pair, bit)
    record, chance = branch(law, op, (0, 0, 2, 4))
    assert (
        record["outcome"] == "odd" and law.load[source] == 1 and law.load[target] != 1
    )
    assert (
        sum(record["before"]["reserve2"]) - sum(record["after"]["reserve2"]) == 2 * paid
    )
    return chance


def witness(graph, k, sign):
    law = preparation(graph, k, sign)
    initial = deepcopy(law)
    route = ROUTE[: k + 1]
    match = 1.0
    for j, (source, target) in enumerate(zip(route, route[1:])):
        address = duet.OFFER_WEIGHTS[0] / 60 / float(touch(law, set(route[j:])))
        match *= address * charged_move(law, source, target, 1)
        assert max(abs(law.cycles.T @ law.electric), default=0) <= 2
    assert law.electric @ law.electric == k
    assert law.reserve2[route[-1]] == duet.MINIMUM2 + 1 and law.reserve2.sum() == 121
    separated = deepcopy(law)
    # A concrete positive neutral return branch; the formula below sums all
    # continuations, including the misses. The half begins at the traveller.
    path = list(reversed((ANCHOR, *route)))
    word = path + path[-2::-1]
    probe = 1.0
    for source, target in zip(word, word[1:]):
        pair = tuple(sorted((source, target)))
        op = event(law, pair, int(source == pair[1]), "reserve")
        record, chance = branch(law, op, (0, 0))
        assert record["outcome"] == "transferred"
        assert law.reserve2[target] == duet.MINIMUM2 + 1
        probe *= chance
    np.testing.assert_array_equal(law.reserve2, separated.reserve2)
    np.testing.assert_array_equal(law.electric, separated.electric)
    np.testing.assert_allclose(law.hands[:, :3], 0, atol=1e-12, rtol=0)
    refund = 1.0
    for source, target in zip(reversed(route[1:]), reversed(route[:-1]), strict=True):
        refund *= charged_move(law, source, target, -1)
    np.testing.assert_array_equal(law.load, initial.load)
    np.testing.assert_array_equal(law.electric, initial.electric)
    np.testing.assert_array_equal(law.reserve2, initial.reserve2)
    return separated, dict(
        launch_match=match, one_probe_word_answers=probe, refund_word_answers=refund
    )


def movement_settings(law, traveller, expected):
    """Exhaust both load settings for every possible placement of the one half."""
    prior = deepcopy(law)
    assert max(abs(law.cycles.T @ law.electric), default=0) <= 2
    kill = None
    for holder in range(law.mesh.n):
        law.reserve2[:] = duet.MINIMUM2
        law.reserve2[holder] += 1
        hits = []
        for index, pair in enumerate(law.mesh.pair):
            for bit in (0, 1):
                outcome = law.load_branch(index, bit)
                if tuple(law.load[pair]) == outcome[:2]:
                    continue
                # The native guard must admit both load branches.
                branches = [law.load_branch(index, winner) for winner in (0, 1)]
                if (
                    min(branch[3] for branch in branches) < duet.MINIMUM2
                    or min(branch[4] for branch in branches) < duet.MINIMUM2
                ):
                    continue
                trial = deepcopy(law)
                op = duet.Opportunity("load", index, bit)
                record = trial.apply(op)
                assert record["before"]["load"] != record["after"]["load"]
                assert traveller in pair
                hits.append((index, bit))
        assert len(hits) == expected
        if kill is None:
            kill = hits
        assert hits == kill
    np.testing.assert_array_equal(law.load, prior.load)
    np.testing.assert_array_equal(law.electric, prior.electric)
    law.reserve2[:] = prior.reserve2
    return kill


def blank(graph, traveller, sign, opposite):
    loads = np.ones(20, int)
    loads[traveller], loads[ANCHOR] = 1 + sign, 1 + (-sign if opposite else sign)
    law = duet.ExponentialRepair(loads, *graph)
    law.hands[:] = np.eye(5)[4]
    law.reserve2[:] = duet.MINIMUM2
    law.reserve2[traveller] += 1
    law.energy2 = law.total()
    return law


def leg(L, kill, safe, start, destination):
    """Probability and clock-weighted probability of arrival before displacement."""
    interior = np.flatnonzero(np.arange(len(kill)) != destination)
    A = L + np.diag(kill)
    Q = A[np.ix_(interior, interior)]
    success = np.linalg.solve(Q, -A[interior, destination])
    if not np.any(kill):
        np.testing.assert_allclose(success, 1, atol=1e-12, rtol=0)
        success[:] = 1
    marks = np.linalg.solve(Q, safe[interior] * success)
    i = list(interior).index(start)
    assert 0 < success[i] <= 1 + 1e-12
    return success[i], marks[i] / success[i]


def echo(law, traveller, settings):
    """The traveller's subsequent load-ready marks until its neutral half returns."""
    p = np.exp(-duet.BETA * (duet.MINIMUM2 / 2 - duet.GAMMA))
    q = p * np.exp(-duet.BETA / 2)
    rates = np.full((law.mesh.n, law.mesh.n), p)
    np.fill_diagonal(rates, q)
    L = (law.divergence @ law.divergence.T) * (p * q / 600)
    h = duet.OFFER_WEIGHTS[0] / 10 * rates[:, traveller]
    kill = np.zeros(law.mesh.n)
    for index, _ in settings:
        a, b = law.mesh.pair[index]
        kill += duet.OFFER_WEIGHTS[0] / 60 * rates[:, a] * rates[:, b]
    safe = h - kill  # every displacement touches the traveller and ticks it
    assert min(safe) > 0
    out = leg(L, kill, safe, traveller, ANCHOR)
    back = leg(L, kill, safe, ANCHOR, traveller)
    probability = out[0] * back[0]
    mean = out[1] + back[1]
    path = list(reversed((ANCHOR, *ROUTE[: ROUTE.index(traveller) + 1])))
    word = path + path[-2::-1]
    m = p * q / 600
    direct = float(np.prod([m / (3 * m + kill[x]) for x in word[:-1]]))
    assert 0 < direct <= probability + 1e-12
    return dict(
        hit=float(probability),
        conditional_ticks=float(mean),
        zero_for_misses=float(probability * mean),
        direct_echo_lower_bound=direct,
    )


def collect():
    if not __debug__:
        raise RuntimeError("Run with Python assertions enabled")
    graph = duet.graph()
    rows = []
    for k, traveller in enumerate(ROUTE):
        results = []
        for sign in (1, -1):
            live, tagged = witness(graph, k, sign)
            kill = movement_settings(live, traveller, 2 if k == 0 else 1)
            control = blank(graph, traveller, sign, False)
            no_kill = movement_settings(control, traveller, 0)
            if k:
                opposite_blank = blank(graph, traveller, sign, True)
                movement_settings(opposite_blank, traveller, 0)
                assert opposite_blank.reserve2.tolist() == control.reserve2.tolist()
            result = dict(
                sign=sign,
                tagged=tagged,
                live=echo(live, traveller, kill),
                blank=echo(control, traveller, no_kill),
            )
            result["per_opening"] = {
                name: tagged["launch_match"] * result["live"][name]
                for name in ("hit", "zero_for_misses")
            }
            assert abs(result["blank"]["hit"] - 1) < 1e-12
            results.append(result)
        for key in ("live", "blank"):
            np.testing.assert_allclose(
                list(results[0][key].values()),
                list(results[1][key].values()),
                atol=1e-12,
                rtol=0,
            )
        D = graph[1]
        G = np.linalg.pinv(D @ D.T)
        contrast = np.eye(20)[traveller] - np.eye(20)[ANCHOR]
        resistance = float(contrast @ G @ contrast)
        p = np.exp(-duet.BETA * (duet.MINIMUM2 / 2 - duet.GAMMA))
        q = p * np.exp(-duet.BETA / 2)
        predicted_ticks = 0.065 * (q + 19 * p) * resistance / (p * q / 600)
        np.testing.assert_allclose(
            results[0]["blank"]["conditional_ticks"], predicted_ticks, atol=1e-9, rtol=0
        )
        rows.append(
            dict(
                home=traveller,
                outward_work=k,
                refund=-k,
                blank_resistance=resistance,
                signs=results,
            )
        )
    # Fix one offset and gain from shells 2 and 3; predict shells 4 and 5.
    forecasts = {}
    for reader in ("live", "blank"):
        durations = [r["signs"][0][reader]["conditional_ticks"] for r in rows]
        predictions = [
            1 + (t - durations[1]) / (durations[2] - durations[1]) for t in durations
        ]
        assert abs(predictions[4] - 4) > 0.1
        forecasts[reader] = dict(
            calibration_shells=[2, 3],
            held_shells=[4, 5],
            predicted_work=predictions[3:],
        )
    return dict(anchor=ANCHOR, rows=rows, affine_clock_work=forecasts)


def verify():
    actual = collect()
    if not same(actual, json.loads(RECEIPT.read_text())):
        raise ValueError("Separation work comparison changed")
    return actual


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
