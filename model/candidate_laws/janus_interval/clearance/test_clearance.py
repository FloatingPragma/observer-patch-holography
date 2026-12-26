"""Audit small automata independently, then check the recovered comparison bits."""

from collections import Counter
from itertools import product
import json

from . import rule, trial


def can_stay_hidden(pairs, steps, emitted):
    """Following equal outputs for this many steps requires a repeated pair."""
    n = len(steps)
    for _ in range(n*(n+1)//2):
        pairs = {
            tuple(sorted((steps[a][i], steps[b][j])))
            for a, b in pairs for i in range(2) for j in range(2)
            if emitted[a][i] == emitted[b][j]
        }
    return bool(pairs)


def census(n):
    stats = Counter()
    for after_zero in product(range(n), repeat=n-1):
        zero = (0,) + after_zero
        reachable_after_flush = set(range(n))
        for _ in range(n-1):
            reachable_after_flush = {zero[q] for q in reachable_after_flush}
        if reachable_after_flush != {0}:
            continue
        for one in product(range(n), repeat=n):
            steps = list(zip(zero, one, strict=True))
            reached = {0}
            for _ in range(n-1):
                reached |= {t for s in reached for t in steps[s]}
            if len(reached) < n:
                continue
            for outputs in product(range(2), repeat=n-1):
                quiet = (0,) + outputs
                debt = [0]*n
                for _ in range(n-1):
                    debt = [quiet[i] + debt[zero[i]] for i in range(n)]
                hit = [1 + debt[i] - debt[one[i]] for i in range(n)]
                if hit[0] != 1 or not all(0 <= x <= 1 for x in hit):
                    continue
                stats["conserved"] += 1
                pairs = {tuple(sorted(steps[q])) for q in range(n) if quiet[q] == hit[q]}
                if pairs:
                    stats["skip"] += 1
                    if not can_stay_hidden(pairs, steps, list(zip(quiet, hit, strict=True))):
                        stats["lossless"] += 1
    return stats


def test_binary():
    # State 0 is fixed. Other reachable states have distinct names.
    assert [census(n) for n in range(1, 5)] == [
        dict(conserved=1), dict(conserved=2), dict(conserved=34, skip=4),
        dict(conserved=1566, skip=342),
    ]


def test_inversion_and_conservation():
    for s, d, e in product(range(3), range(2), range(2)):
        t, a = rule.transition(s, d)
        _, b = rule.transition(t, e)
        assert trial.decode([a, b]) == [d]
        assert (s == rule.QUEUED) + d == (a != 0) + (t == rule.QUEUED)
        assert rule.transition(s, 0)[0] == rule.REST


def test_complete_histories():
    data = trial.collect()
    assert data == json.loads(trial.RECORD.read_text(encoding="utf-8"))
    panels = data["panels"]
    assert sum(p["directed"] for p in panels) == 261120
    assert [(p["products"], p["combined"]) for p in panels] == [
        (3, 3), (3, 3), (30, 32), (30, 30), (32, 32)
    ]
    assert [len(p["changed"]) for p in panels] == [0, 0, 0, 0, 51]
