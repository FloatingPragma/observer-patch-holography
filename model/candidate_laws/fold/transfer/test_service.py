"""Check both the reported sign and what a later blind test could distinguish."""

from fractions import Fraction as Q
from itertools import product
from math import log, sqrt
import json

from .. import play, law
from . import matched
from .service import (
    FILE,
    ARMS,
    INPUT,
    SIGNS,
    X,
    Y,
    Z,
    frames,
    rotate,
    ports,
    compose,
    script,
    release,
    read,
    reconstruct,
    architecture,
)


def paths(tips, plan):
    pending = [((), 1, play.initial(tips))]
    while pending:
        signs, weight, table = pending.pop()
        if len(signs) == len(plan):
            yield signs, weight
            continue
        indices, choices = plan[len(signs)]
        k = 0
        for i in indices:
            k = 2 * k + int(signs[i] > 0)
        q = choices[k]
        d = q[play.selected(q)[0]]
        m = law.dot(play.vector(table, q), d)
        assert abs(m) <= 1
        for s in SIGNS:
            p = Q(1 + s * m, 2)
            if p:
                pending.append((signs + (s,), weight * p, play.after(table, q, s)))


def test_native_chart_choices():
    assert len(frames()) == 5
    for frame in frames():
        group = (ports, *frame)
        for g, h in product(group, repeat=2):
            assert compose(g, h) in group
            for v in law.axes:
                assert rotate(rotate(v, frame, g), frame, h) == rotate(
                    v, frame, compose(g, h)
                )
        for g in frame:
            assert compose(g, g) == ports
            assert not any(i == j for i, j in enumerate(g))


def report_law(arm, controlled):
    p = dict.fromkeys(matched.KEYS, Q(0))
    for signs, w in paths(INPUT, script(arm, frames()[0], matched=controlled)):
        p[signs[-5], *signs[-3:]] += w
    assert sum(p.values()) == 1
    return p


def test_reset_is_a_cue_and_matching_removes_it():
    assert report_law("X", False) != report_law("turn X", False)
    probs = {arm: report_law(arm, True) for arm in ARMS}
    for a in "XYZ":
        assert probs[a] == probs["turn " + a]
    for r in matched.KEYS:
        assert probs["pass"][r] == sum(probs[a][r] for a in "XYZ") - 2 * probs["XY"][r]
        for arm in ARMS:
            assert probs[arm][r] == reference(arm, r)


def reference(arm, r):
    if arm in ("X", "turn X", "pass"):
        return Q(1 + read(*r), 16)
    return Q(1, 16)


def test_matched_frequencies():
    eps = sqrt(log(54400) / 4096)
    records = json.loads(matched.FILE.read_text())
    assert set(records) == {"20", "80"}
    for record in records.values():
        counts = record["counts"]
        p = matched.products(counts)
        assert set(p) == set(ARMS)
        for arm, values in counts.items():
            assert sum(values) == 2048
            assert (
                abs(p[arm] / 2048 - (1 if arm in ("pass", "X", "turn X") else 0.5))
                <= eps
            )
            for n, r in zip(values, matched.KEYS, strict=True):
                assert abs(n / 2048 - reference(arm, r)) <= eps


def test_every_positive_branch():
    for arm in ARMS:
        readings = list(paths(INPUT, script(arm, frames()[0])))
        assert sum(p for _, p in readings) == 1
        positive = sum(p for s, p in readings if read(s[-5], *s[-3:]) == 1)
        assert positive == (1 if arm in ("X", "turn X", "pass") else Q(1, 2))


def test_all_matrix_units_with_spectators():
    # The unnormalized map is linear. Evaluate even signed basis
    # directions by differences of physical inputs, never as states.
    frame = frames()[0]
    for tips in product((X, Y, Z, (-1, 0, 0)), repeat=2):
        table = play.initial(tips)
        for axis, g in zip((X, Y, Z), frame, strict=True):
            m = law.dot(tips[0], axis)
            q = (axis, None)
            measured = dict.fromkeys(table, 0)
            for s in SIGNS:
                p = Q(1 + s * m, 2)
                if p:
                    after = play.after(table, q, s)
                    for w in measured:
                        measured[w] += p * after[w]
            turned = play.initial((rotate(tips[0], frame, g), tips[1]))
            assert measured == {w: Q(table[w] + turned[w], 2) for w in table}


def test_hidden_answer_forecast_and_reversed_service():
    reports = json.loads(FILE.read_text())
    for size, g in architecture.bind().items():
        p = reports[str(size)]["positive"]
        assert p["pass"] == 512 and p["XY"] < 512
        eps = sqrt(log(3200) / 1024)
        for arm in ARMS:
            expected = 1 if arm in ("X", "turn X", "pass") else 0.5
            assert abs(p[arm] / 512 - expected) <= eps
            plan = script(arm, frames()[0])
            assert release(g, 395000000, plan, False) == release(
                g, 395000000, plan, True
            )
        guess = reconstruct(p["X"], p["Y"], p["Z"], p["XY"])
        assert abs(guess - 1) <= 5 * eps
