"""Verify the 295 question from its sender at 294 and the actual predecessor slots."""

from collections import Counter
from itertools import permutations
from pathlib import Path
import json

import numpy as np
from scipy.stats import hypergeom

from model.candidate_laws.unison_thread.reading_check import check_readings
from model.candidate_laws.unison_thread.seat_range import early
from model.candidate_laws.unison_thread.seat_range.test_range import reverse

ORDERS = np.argsort(list(permutations(range(3))), axis=1)


def test_observations():
    table = json.loads(json.dumps(early.report()))
    check_readings(table, json.loads((Path(__file__).parent / "early.json").read_bytes()))
    records = {i: (h, y) for i, h, y in table["hits"]}
    ballot = early.timing.e.r.prior.read(early.timing.e.r.KEY)[0]["partners"]
    rule = Counter()
    counts = Counter()
    draws = set()
    for key, setting, p in early.rim.packets():
        index = int(key)
        order = np.take_along_axis(p["neighbors"][None], ORDERS[p["slots"][:6]], axis=2)
        w = p["word"]
        gate = w[4, 294, 0] == 52
        inputs = w[5, 294, np.flatnonzero(order[5, 294] == 295)[0]]
        chosen = inputs == 68
        win = np.unpackbits(p["winner"][5])
        draws.add(p["winner"][5].tobytes())
        assert bool(win[342]) == (p["lo"][1, 0] > p["hi"][1, 0])
        assert (index in records) == (gate and chosen)
        loads = w[4, :, -1] // 3 % 3
        m, g, a, sign, _ = setting
        if m < 2 and a < 2:
            h = early.OUTSIDE[np.argmax(loads[list(early.OUTSIDE)])] if gate else 0
            for j, fact in enumerate(
                (True, gate and inputs // 9 == 7, chosen and gate, win[342] == 0)
            ):
                counts[str(h), sign, j] += int(fact)
        if not gate:
            continue
        (seat,) = np.flatnonzero(loads[list(early.OUTSIDE)] == 2)
        h = early.OUTSIDE[seat]
        if chosen:
            assert records[index][0] == h
            assert (reverse(dict(word=w, lab=order), 1) == h) == (
                records[index][1] == "identified"
            )
        if h == 294:
            # Low 294 wins against 300, high 294 against 213. High 295 wins against 294.
            if (win[208], win[204], win[342]) == (1, 0, 0):
                assert chosen
                rule["guaranteed"] += 1
        # Actual contact ancestors, independently traversed on each output.
        stack = [(294, 295)]
        done = set()
        cone = early.cone(loads, ballot)
        while stack:
            a, b = stack.pop()
            if (a, b) in done:
                continue
            done.add((a, b))
            assert not {a, b} & early.REMOTE
            assert any((a, b, phase) in cone for phase in (-1, 0, 1))
            for u, v in [(a, b), (b, a)]:
                for peer in order[5, u]:
                    if peer == v:
                        break
                    stack.append((min(peer, u), max(peer, u)))
    assert rule["guaranteed"] > 0
    assert len(draws) == 960
    for h, pair in table["posthoc"]["minus_then_plus"].items():
        assert [[counts[h, s, j] for j in range(4)] for s in (-1, 1)] == pair


def test_conditional_totals():
    table = json.loads((Path(__file__).parent / "early.json").read_bytes())
    for group in ("primary", "control"):
        prob = np.array([1.0])
        for row in table["strata"]:
            if (row["width"] == 2) != (group == "control") or row["axis"] == 2:
                continue
            n = sum(row["observed"])
            prob = np.convolve(prob, hypergeom.pmf(np.arange(n + 1), 64, 32, n))
        observed = table[group]
        assert abs(prob[observed["minus"] :].sum() - observed["upper_tail"]) < 1e-12
    posthoc = table["posthoc"]
    for key, trials, successes in (
        ("eligible_within_seat", 0, 1),
        ("marked_within_seat", 0, 2),
        ("marked_within_eligible", 1, 2),
    ):
        prob = np.array([1.0])
        for h in early.OUTSIDE:
            n, p = posthoc["minus_then_plus"][str(h)]
            if n[trials] + p[trials]:
                k = n[successes] + p[successes]
                prob = np.convolve(
                    prob,
                    hypergeom.pmf(
                        np.arange(k + 1), n[trials] + p[trials], n[trials], k
                    ),
                )
        point = posthoc[key]
        assert abs(prob[point["minus"] :].sum() - point["upper_tail"]) < 1e-12
