"""Check the intervention, third tag, measured energy contrast and support."""

import json
from collections import Counter
from math import sqrt

import numpy as np
from ....unison_loom import balance, connection
from ....unison_reply import front
from ...echo.test_echo import compare
from . import bound, fresh, neighborhood, read, runs, transfer


def saved(name):
    return json.loads((runs.HERE / f"{name}.json").read_bytes())


def test_active_responses():
    obs = read.report()
    compare(obs, saved("read"))
    assert obs["totals"] == dict(
        sign=44, order=6, later_sign=4, current=2, electric=2, rings=2, duration=0
    )
    for a, site in [(18, 9), (0, 18)]:
        row = obs["cases"][f"202612564-{a}"]
        assert row["detector"] == site
        assert row["signs"] == [-1, 1]
        assert row["change"]["order"] is None
    changed = [k for k, r in obs["cases"].items() if r["change"]["current"]]
    assert changed == ["202612334-6", "202612337-2"]
    for key in changed:
        r = obs["cases"][key]
        assert r["change"]["electric"] == 3 and r["change"]["rings"] == 4


def test_fresh_pairs():
    r = transfer.report()
    compare(r, saved("transfer"))
    assert (r["signs"]["observed"], r["switches"]["n"], r["switches"]["observed"]) == (
        47,
        90,
        11,
    )
    assert r["fourth"] == 11 and r["stops"] == 0
    for k in ("signs", "switches"):
        lo, hi = r[k]["central_99"]
        assert lo <= r[k]["observed"] <= hi
    # Independent acquisition check only. These uniforms are not in the reader.
    for row in r["trials"]:
        u = np.random.default_rng([202612605, row["index"], 0]).random()
        assert [1 if u < p else -1 for p in r["probabilities"]] == row["signs"]
    assert sum(sum(row["writes"]) for row in r["trials"]) == 2066
    assert abs(
        r["estimates"]["electric_estimate"] - r["estimates"]["kinetic"]
    ) < 3 / sqrt(6 * 11)


def support(i, t):
    """Count in another legal service order, branching only on odd sums."""
    m = front.field.layout(i)
    lookup = {tuple(p): j for j, p in enumerate(m.pair)}
    visits = t["lab"][2]
    order = []
    left = [3] * 20
    while any(left):
        for j in range(20):
            if not left[j]:
                continue
            a = int(visits[j, left[j] - 1])
            if left[a] and visits[a, left[a] - 1] == j:
                order.append(tuple(sorted((a, j))))
                left[j] -= 1
                left[a] -= 1
                break
        else:
            raise ValueError("cycle")
    c = balance.loops(i, balance.design(i)[0]).astype(int)[:, [0, 7, 10]]
    loads = (front._words(i)[1, :, -1] // 3 % 3).tolist()
    out = Counter()

    def visit(k, multiplicity, curl):
        if k == 30:
            out[tuple(curl)] += multiplicity
            return
        a, b = order[-1 - k]
        e = lookup[a, b]
        x, y = loads[a], loads[b]
        conditional = e in (3, 27)
        if conditional and y != 1:
            return
        low, odd = divmod(x + y, 2)
        for n in [low] if conditional or not odd else [low, low + 1]:
            loads[a], loads[b] = n, x + y - n
            count = multiplicity * (2 if not odd and not conditional else 1)
            visit(k + 1, count, curl + (n - x) * c[e])
        loads[a], loads[b] = x, y

    visit(0, 1, np.zeros(3, int))
    return out, c


def test_assignment_bound():
    r = bound.report()
    compare(r, saved("bound"))
    rows = r["result"]["rows"]
    i, t, h = transfer.reference()
    counts, c = support(i, t)
    assert counts == {tuple(row["curl"]): row["choices"] for row in rows}
    assert len(rows) == 53 and sum(counts.values()) == 247726080
    for row in rows:
        assert 0.32782 < row["field"][0] <= row["field"][1] < 0.438
    # Independent diagonalization on each observed switch.
    trials = saved("transfer")["trials"]
    arms = iter(fresh.load())
    for trial in trials:
        a, b = next(arms)[1], next(arms)[1]
        if "cost" not in trial:
            continue
        m = front.field.layout(i)
        mesh = connection.Mesh(i)
        energies = []
        for arm in (a, b):
            j, u, _ = arm
            f = front._gains(m, front._words(j)[:3], u["lab"][:3])
            links = runs.wake.heat.decode(m, (u["lo"][0] - u["hi"][0]) / sqrt(12))
            E = np.zeros_like(links)
            for gain in f:
                links, E = mesh.step(links, E, gain)
            energies.append(
                np.vdot(E, E).real / 10
                - 6 / 25 * mesh.loops(links).trace(axis1=1, axis2=2).real.sum()
            )
            if arm is a:
                curl = (f[2] @ c).tolist()
                assert curl == neighborhood.collect(j, u["lab"][2], front._words(j)[2])
        (row,) = [r for r in rows if tuple(r["curl"]) == tuple(curl)]
        delta = energies[1] - energies[0]
        assert row["field"][0] - 1e-12 < delta < row["field"][1] + 1e-12
        assert abs(delta - trial["cost"]["total"]) < 1e-12
        if trial["index"] == 89:
            assert row["field"][1] <= 0.364511
        if trial["index"] == 11:
            assert row["field"][0] >= 0.418529
    assert "cost" in trials[89] and "cost" in trials[11]


def test_remote_and_local_ambiguity():
    data = neighborhood.report()
    compare(data, saved("neighborhood"))
    small, large = (data["settings"][key] for key in ("small", "large"))
    assert small["writes"] == [19, 20] and large["writes"] == [11, 8]
    assert data["original"]["curl"] == small["reading"]["curl"] == [-1, -1, -1]
    assert large["reading"]["curl"] == [-1, 0, -1]
    assert abs(small["ring_contrast"]) < 1e-11
    assert abs(large["ring_contrast"] + 0.01912375134) < 1e-11
    assert data["original"]["interval"][0] >= 0.418529
    assert large["reading"]["interval"][1] <= 0.399406
    assert data["independent_meter_sd"] > 60 * abs(large["ring_contrast"])
    for a, b in zip(small["arms"], large["arms"], strict=True):
        assert a["root_at_three"] == b["root_at_three"]
        assert a["changed_roots"] == [9, 19] and not a["changed_at_four"]
        assert b["changed_roots"] == [5, 9, 12, 14, 18, 19] and b["changed_at_four"]
        assert -0.12 < b["force"] < -0.11
        assert a["force"] == 0
