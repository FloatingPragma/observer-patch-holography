"""Separate a source sign's route from later probe selection on three bearings."""

from copy import deepcopy
from itertools import combinations, pairwise
import json
from math import exp, prod, sqrt

import numpy as np

from ... import candidate as law
from ...quantum.instrument import Branch, event
from ..flight import compass
from ..flight.polarization import HANDS
from . import generate
from .release import opening

PEERS = (1, 4, 6)
EXPOSURE = (590, 505, 420, 335, 250)
OFFER = prod(13 / n for n in EXPOSURE)


def close(x, y):
    np.testing.assert_allclose(x, y, rtol=0, atol=1e-12)


def survey():
    """Use only the twelve lists of recipients and fellow participants."""
    groups = json.loads(compass.OUT.read_text())["records"]["groups"]
    edges, adj = compass.recover(groups)
    d = compass.distance(adj, 0)
    assert sorted(adj[0]) == list(PEERS)
    assert [h for h in d if d[h] == max(d.values())] == [13] and d[13] == 5
    paths = [(13,)]
    for _ in range(d[13]):
        paths = [
            p + (h,) for p in paths for h in sorted(adj[p[-1]]) if d[h] == d[p[-1]] - 1
        ]
    assert sorted(p[-2] for p in paths) == sorted(PEERS * 2)
    # Spectral bearings as in geometry/ball.py, evaluated on the recovered map.
    laplace = 3 * np.eye(20)
    for a, b in edges:
        laplace[a, b] = laplace[b, a] = -1
    eig, vectors = np.linalg.eigh(laplace)
    close(eig[1:4], 3 - sqrt(5))
    assert abs(eig[0]) < 1e-12 and eig[4] > 1
    n = vectors[:, 1:4] * sqrt(20 / 3)
    close(n[list(PEERS)] @ n[0], sqrt(5) / 3)
    close(n[list(PEERS)] @ n[list(PEERS)].T, (2 * np.eye(3) + 1) / 3)
    _, slots, _, _ = generate.table()
    for path in paths:
        counts = tuple(
            int(np.isin(slots, path[i:]).any(axis=1).sum()) for i in range(5)
        )
        assert counts == EXPOSURE
    return paths, n[list(PEERS)]


def arm(path, sign, hand):
    """Answers through a strict contact, then both settings of the probe."""
    j = path[-2]
    loads = np.ones(20, int)
    loads[[0, 13]] += sign
    loads[list(PEERS)] -= sign
    labels = np.full(20, 7, int)
    labels[13] = 9
    labels[list(PEERS)] = 6
    sim = opening(labels, loads)
    sim.hands[13] = hand
    assert sim.energy2 == 149 and loads.sum() == 20 - sign
    prefix = 1.0
    v = hand.copy()
    for h, k in pairwise(path[:4]):
        moving = int((h > k) != (sign < 0))
        op = event(sim, sorted((h, k)), moving)
        rec, ans = sim.compare(op, Branch([0, 0]))
        assert rec["outcome"] == "odd" and sim.load[k] == 1 + sign
        prefix *= prod(a["probabilities"][0] for a in ans[:2])
        v = law.pulse(rec["port"], -sign * np.pi / 6) @ v

    h = path[3]
    rates = []
    for bit in (0, 1):
        op = event(sim, sorted((h, j)), bit)
        end = deepcopy(sim)
        rec, ans = end.compare(op, Branch([0, 0]))
        assert rec["outcome"] == "strict"
        assert end.reserve2[j] == end.reserve2[0] == 7 and end.load[j] == 1
        prior = prefix * prod(a["probabilities"][0] for a in ans[:2])
        target = 4 + int(j > h)
        assert ans[target]["home"] == j
        tags = np.array(ans[target]["probabilities"])
        for a in ans[2:4]:
            close(a["probabilities"], np.array([2, 2, 11]) / 15)
        sense = (2 * bit - 1) * (1 if h < j else -1)
        q = abs((law.pulse(rec["port"], sense * np.pi / 6) @ v)[4]) ** 2
        close(tags, [(1 - q) / 2, 0, 0, (1 - q) / 2, q])
        d = upper(7)
        expected = d * (d * tags[4] + (1 - tags[4]) * (d + exp(-7 / 32)) / 2)
        # Replay each possible tag at j and sum it out.
        observed = np.zeros(2)
        for tag in (0, 3, 4):
            choices = [0, 0, 2, 2] + ([ans[4]["answer"]] if target == 5 else []) + [tag]
            state = deepcopy(sim)
            _, answers = state.compare(op, Branch(choices))
            close(answers[target]["probabilities"], tags)
            for move in (0, 1):
                probe = deepcopy(state)
                setting = int(bool(move) != (sign > 0))
                row, hits = probe.compare(event(probe, (0, j), setting), Branch([0, 0]))
                assert row["outcome"] == "odd" and (probe.load[0] == 1) == bool(move)
                observed[move] += tags[tag] * prod(
                    a["probabilities"][0] for a in hits[:2]
                )
        close(observed, expected)
        close(prior, upper(9) * upper(8) * upper(7) ** 4 * upper(6) ** 2)
        rates.append(observed[1])
    return float(np.mean(rates)), float(prior)


def upper(r):
    return exp((law.GAMMA - r / 2) / 16)


def panel(paths, bearings, sign):
    inputs = {k: HANDS[k] for k in ("upper3", "upper4", "plus", "left", "oblique")}
    inputs["opposite"] = HANDS["oblique"].copy()
    inputs["opposite"][4] *= -1
    readings = {}
    for name, hand in inputs.items():
        by_peer = {j: [] for j in PEERS}
        for path in paths:
            value, prior = arm(path, sign, hand)
            by_peer[path[-2]].append(value)
        readings[name] = np.array([np.mean(by_peer[j]) for j in PEERS])
    centre = (readings["upper3"] + readings["upper4"]) / 2
    close(centre, (readings["oblique"] + readings["opposite"]) / 2)
    response = np.column_stack(
        [readings[k] - centre for k in ("upper3", "plus", "left")]
    )
    singular = float(np.linalg.svd(response, compute_uv=False)[-1])
    assert singular > (0.0061 if sign < 0 else 0.0003)
    approval = readings["oblique"]
    held = centre + response @ np.array([0, 0.6, 0.8])
    close(held, approval)
    lengths = np.linalg.norm(response, axis=1)
    assert min(lengths) > 0.027
    unit = response / lengths[:, None]
    dots = [float(unit[i] @ unit[j]) for i, j in combinations(range(3), 2)]
    assert max(map(abs, dots)) - min(map(abs, dots)) > 0.07
    # Unrestricted common linear recalibration does fit a full-rank bearing triple.
    changed = np.linalg.solve(bearings, response)
    close(bearings @ changed, response)
    assert np.linalg.cond(changed) > 2
    raw = approval * (4 * OFFER * prior)
    selected = raw / raw.sum()
    opposite = readings["opposite"]
    assert max(abs(selected - opposite / opposite.sum())) > 0.003
    return dict(
        dots=dots,
        minimum_singular=singular,
        approval=approval.tolist(),
        raw=raw.tolist(),
        selected=selected.tolist(),
        opposite=(opposite / opposite.sum()).tolist(),
        held=held.tolist(),
        prior=prior,
        response=response.tolist(),
        stretch=float(np.linalg.cond(changed)),
    )


def verify():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    paths, bearings = survey()
    panels = {str(s): panel(paths, bearings, s) for s in (-1, 1)}
    return dict(routes=[list(p) for p in paths], exposure=OFFER, panels=panels)


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
