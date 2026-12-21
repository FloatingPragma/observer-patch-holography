"""A minimum-budget arrival, with a fixed analyser on the opposite sign."""

from copy import deepcopy
from itertools import pairwise, product
import json
from math import prod
from pathlib import Path
import sys

import numpy as np

from ...quantum.instrument import Branch, event
from ...receipts import same
from ..radar.release import crossed, opening
from .polarization import E, HANDS, SLOTS
from .read import turn

OUT = Path(__file__).with_suffix(".json")
PANELS = ("00", "01", "11", "10")
SPARES = (None, 4, 8)
BIT = 0
VACANCY = (turn(5, 1) @ turn(0, 1) @ turn(1, 1) @ turn(0, 1)).conj().T @ E


def close(x, y):
    np.testing.assert_allclose(x, y, atol=2e-12, rtol=0)


def prices(spare, opening=False):
    assert spare in SPARES
    r = np.full(20, 6, dtype=int)
    if opening:
        r[[0, 13]] = 8, 9
        r[[1, 2, 18, 8, 3]] = 7
    else:
        r[[2, 3]] = 7
    if spare is not None:
        r[3 if opening and spare == 8 else spare] += 1
    return r


def prepared(hand, panel, spare=None):
    """Return the pre-meeting simulation and the probability of this exact prefix."""
    assert panel in PANELS
    close(np.linalg.norm(hand), 1)
    close(hand[:3], 0)
    loads = np.ones(20, int)
    loads[0], loads[13] = 2, 0
    sim = opening(prices(spare, opening=True), loads)
    sim.hands[0], sim.hands[13] = hand, VACANCY
    weight = 1.0
    for route in ((0, 1, 2), (13, 18, 8, 3)):
        for a, b in pairwise(route):
            if a in (0, 1) and panel[a] == "1":
                op = event(sim, (a, b), 1)
                row, answers = sim.compare(op, Branch([0, 0]))
                assert row["outcome"] == "odd" and row["before"] == row["after"]
                weight *= (
                    SLOTS[op] / 1200 * prod(r["probabilities"][0] for r in answers)
                )
            debit, chance = crossed(sim, a, b)
            assert debit == 1
            weight *= chance
    assert weight > 0 and sim.load[2] == 2 and sim.load[3] == 0
    assert max(abs(sim.cycles.T @ sim.electric)) <= 2
    assert sim.electric @ sim.electric == 5
    assert np.array_equal(sim.reserve2 + np.isin(np.arange(20), [2, 3]), prices(spare))
    close(sim.hands[:, :3], 0)
    close(abs(np.delete(sim.hands[:, 4], [2, 3])), 1)
    return sim, float(weight)


def compare(hand, panel, spare=None):
    """Keep both ready at strict. Sum all work answers and read tags at 3."""
    sim, prefix = prepared(hand, panel, spare)
    op = event(sim, (2, 3), BIT)
    tags = np.zeros(5)
    for i, j in product(range(3), repeat=2):
        test = deepcopy(sim)
        key = (0, 0, i, j)
        row, replies = test.compare(op, Branch(key))
        assert row["outcome"] == "strict" and np.all(test.load == 1)
        assert np.array_equal(test.reserve2, prices(spare))
        assert np.flatnonzero(abs(test.cycles.T @ test.electric) > 2).tolist() == [0, 7]
        assert replies[4]["home"] == 2 and replies[5]["home"] == 3
        close(replies[4]["probabilities"], [0, 0, 0, 0, 1])
        assert replies[4]["answer"] == 4
        p = prod(replies[k]["probabilities"][r] for k, r in enumerate(key))
        tags += p * np.array(replies[5]["probabilities"])
    ready = float(tags.sum())
    assert 0 < ready <= 1
    tags /= ready
    # A hold immediately before a transfer cancels its upper rotation.
    x = hand.copy()
    for h, port in zip(panel, (1, 0), strict=True):
        if h == "0":
            x = turn(port, -1) @ x
    q = abs((turn(5, -1) @ x)[4]) ** 2
    close(tags, [(1 - q) / 2, 0, 0, (1 - q) / 2, q])
    weight = prefix * ready * SLOTS[op] / 1200
    assert 0 < weight < prefix
    return dict(tag4=float(tags[4]), tags=tags.tolist(), weight=weight, ready=ready)


def collect():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    by_spare = {}
    table = None
    for spare in SPARES:
        data = [[compare(h, p, spare) for p in PANELS] for h in HANDS.values()]
        w = np.array([[r["weight"] for r in row] for row in data])
        assert (w > 0).all()
        close(w / w[0], 1)
        q = np.array([[r["tag4"] for r in row] for row in data])
        if table is None:
            table = q
        close(q, table)
        by_spare[str(spare)] = dict(
            initial=prices(spare, opening=True).tolist(),
            final=prices(spare).tolist(),
            weights=w[0].tolist(),
        )
    tag4 = dict(zip(HANDS, table, strict=True))
    common = np.array(by_spare["None"]["weights"])
    close(np.array(by_spare["4"]["weights"]) / common, 1)
    close(np.array(by_spare["8"]["weights"]) / common, np.exp(-1 / 32))
    slopes = np.array([tag4[k] - 0.5 for k in ("upper3", "plus", "left")]).T
    singular = np.linalg.svd(slopes[:3], compute_uv=False)
    assert singular[-1] > 0.174
    for name, h in HANDS.items():
        z = h[3].conjugate() * h[4]
        v = [abs(h[3]) ** 2 - abs(h[4]) ** 2, 2 * z.real, 2 * z.imag]
        measured = np.linalg.solve(slopes[:3], tag4[name][:3] - 0.5)
        close(measured, v)
        close(0.5 + slopes[3] @ measured, tag4[name][3])
    # Keep the vacancy input fixed and change only the strict setting.
    test, _ = prepared(E, "00")
    row, replies = test.compare(event(test, (2, 3), 1), Branch((0, 0, 2, 2)))
    assert row["outcome"] == "strict" and replies[4]["home"] == 2
    control = replies[4]["probabilities"][4]
    close(control, abs((turn(5, -1) @ turn(5, -1) @ E)[4]) ** 2)
    assert 0.93 < control < 0.94
    return dict(
        panels=list(PANELS),
        final_bit=BIT,
        opposite_bit_tag4_at_2=control,
        trials=len(PANELS) * len(HANDS) * len(SPARES),
        vacancy=[[float(z.real), float(z.imag)] for z in VACANCY[3:]],
        by_spare=by_spare,
        tag4={k: v.tolist() for k, v in tag4.items()},
        singular=singular.tolist(),
        response=slopes.tolist(),
    )


def verify():
    result = collect()
    saved = json.loads(OUT.read_text())
    if not same(result, saved):
        raise ValueError("Funded arrival changed")
    # The exact-word probabilities lie below the ordinary absolute tolerance.
    for k, row in saved["by_spare"].items():
        close(np.array(row["weights"]) / result["by_spare"][k]["weights"], 1)
    return result


if __name__ == "__main__":
    if sys.argv[1:] == ["--write"]:
        OUT.write_text(json.dumps(collect(), indent=2) + "\n")
    else:
        print(json.dumps(verify(), indent=2))
