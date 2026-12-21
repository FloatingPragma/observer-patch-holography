"""Calibrate edge work on the four price-matched cuts by reversing a fresh pair."""

from itertools import product
import json
from pathlib import Path
import sys

import numpy as np

from model.candidate_laws.duet import candidate as law
from model.candidate_laws.duet.quantum.instrument import Branch, event
from model.candidate_laws.duet.receipts import same

from . import prepare

OUT = Path(__file__).with_suffix(".json")
A, B = prepare.A, prepare.B
PAID = prepare.EDGES
PROBES = {"A": (6, 5), "B": (11, 14)}


def credit(bill):
    """Change of the joint reserve in whole units, using only the two receipts."""
    before, after = bill
    gain2 = sum(after) - sum(before)
    assert gain2 % 2 == 0
    return gain2 // 2


def decode(gplus, gminus):
    """Squared entrance value from two strict net credits in whole units."""
    assert (gplus - gminus) % 4 == 0
    return ((gplus - gminus) // 4) ** 2


def contact(sim, kind, a, b, sign=None):
    load = kind in ("odd", "strict")
    if kind == "odd":
        bit = int((a < b) == (sign < 0))
        assert sim.load[a] == 1 + sign and sim.load[b] == 1
    else:
        bit = int(a > b)
    op = event(sim, sorted((a, b)), bit, "load" if load else "reserve")
    tail = {"odd": (2, 4), "strict": (2, 2, 4, 4)}.get(kind, ())
    row, _ = sim.compare(op, Branch((0, 0) + tail))
    assert row["outcome"] == kind
    sim.check()
    return [row[side]["reserve2"] for side in ("before", "after")]


def replay(i, j, target=None, t=None):
    """Tag 4 representative of the same ten offers. Probes start before writing."""
    loads = np.ones(20, int)
    loads[list(PAID[i])] = [0, 2]
    if target:
        neighbours = PROBES[target]
        assert prepare.ACTIVE.isdisjoint(neighbours)
        loads[list(neighbours)] = [1 + t, 1 - t]
    sim = law.ExponentialRepair(loads, *prepare.graph())
    sim.hands[:] = np.eye(5)[4]
    sim.reserve2.fill(6)
    if target:
        sim.reserve2[list(neighbours)] = 8
    sim.energy2 = sim.total()
    assert sim.energy2 == (132 if target else 124)
    sim.check()
    bills = {}
    for kind, a, b in prepare.word(i, j):
        bill = contact(sim, kind, a, b)
        for name, edge in PAID.items():
            if (a, b) == edge:
                bills[name] = bill
    assert len(bills) == 2
    return sim, bills


def measure(i, j, target, t, core, bills, interrupt=False):
    sim, prior = replay(i, j, target, t)
    assert bills == prior
    arrivals = PROBES[target]
    expected = core.reserve2.copy()
    expected[list(arrivals)] += 2
    np.testing.assert_array_equal(sim.reserve2, expected)
    assert sim.energy2 - core.energy2 == 8
    if target != j:
        for path in prepare.PATHS:
            path = path if j == "A" else path[::-1]
            for x, y in zip(path[:-1], path[1:], strict=True):
                assert credit(contact(sim, "transferred", x, y)) == 0
    a, b = PAID[target]
    x, y = arrivals
    assert sim.reserve2[[a, b]].tolist() == [7, 7]
    assert credit(contact(sim, "odd", x, a, t)) == -1
    assert credit(contact(sim, "odd", y, b, -t)) == -1
    assert sim.load[[a, b]].tolist() == [1 + t, 1 - t]
    assert sim.reserve2[[a, b]].tolist() == [7, 7]
    assert int(sim.reserve2.sum()) == 122
    if interrupt:
        assert target == i and t == -1
        f = {"A": 5, "B": 3}[target]
        op = law.Opportunity("face", f, sim.face_homes[f].index(x))
        row, _ = sim.compare(op, Branch((0,) * 5))
        assert row["outcome"] == "released"
        assert sim.reserve2[[a, b]].tolist() == [7, 7]
    bill = contact(sim, "strict", a, b)
    assert np.all(sim.load == 1)
    # Exhibit a completion after taking the measurement. No later payment enters it.
    while np.max(abs(sim.cycles.T @ sim.electric)) > 2:
        f = int(np.argmax(abs(sim.cycles.T @ sim.electric)))
        row, _ = sim.compare(law.Opportunity("face", f, 0), Branch((0,) * 5))
        assert row["outcome"] == "released"
    sim.check()
    return bill


def collect():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    result = {}
    for i, j in product("AB", repeat=2):
        core, bills = replay(i, j)
        supplied = prepare.prepare(i, j)
        np.testing.assert_array_equal(core.reserve2, supplied.reserve2)
        assert np.all(core.load == 1)
        passive = {}
        tests = {}
        for name in PAID:
            gain = credit(bills[name])
            # On these two contacts, one gains two halves and the other none.
            assert gain in (0, 1)
            passive[name] = 2 - gain if gain else 0
            plus, minus = [measure(i, j, name, t, core, bills) for t in (1, -1)]
            gp, gm = credit(plus), credit(minus)
            assert gp + gm == 2
            stored = decode(gp, gm)
            assert stored == passive[name] == int(name == i)
            tests[name] = dict(plus=plus, minus=minus, credits=[gp, gm], stored=stored)
        interrupted = measure(i, j, i, -1, core, bills, interrupt=True)
        assert credit(interrupted) == 1
        assert tests[i]["credits"][0] + credit(interrupted) != 2
        result[i + j] = dict(
            interrupted_minus=interrupted,
            original=bills,
            original_work=passive,
            prices2=core.reserve2.tolist(),
            active=tests,
        )
    for j in "AB":
        assert result["A" + j]["prices2"] == result["B" + j]["prices2"]
    for i in "AB":
        assert result[i + "A"]["active"] == result[i + "B"]["active"]
    return dict(
        added_work=4,
        probes={key: list(pair) for key, pair in PROBES.items()},
        cases=result,
    )


def verify():
    data = collect()
    assert same(data, json.loads(OUT.read_text()))
    return data


if __name__ == "__main__":
    if sys.argv[1:] == ["--write"]:
        OUT.write_text(json.dumps(collect(), indent=2) + "\n")
    else:
        print(verify()["cases"]["AB"]["active"])
