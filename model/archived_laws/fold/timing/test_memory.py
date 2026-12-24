"""Check the continuation against algebra independent of the measurement code."""

from fractions import Fraction as Q
from itertools import product
import json

from .. import law, play
from .panels import (
    ANGLES,
    HERE,
    SIGNS,
    X,
    Y,
    Z,
    delivered,
    echo,
    opportunity,
    read,
    schedule,
)
from .score import evaluate


def step(table, question):
    i = play.selected(question)[0]
    m = law.dot(play.vector(table, question), question[i])
    assert -1 <= m <= 1
    for s in SIGNS:
        if s * m != -1:
            yield s, Q(1 + s * m, 2), play.after(table, question, s)


def test_all_echo_branches():
    for tips, script, labels, poles, repeats in echo():
        branches = [((), 1, play.initial(tips))]
        for indices, (q,) in script:
            assert not indices
            branches = [
                (history + (s,), weight * p, new)
                for history, weight, state in branches
                for s, p, new in step(state, q)
            ]
        assert sum(p for _, p, _ in branches) == 1
        if poles:
            assert all(signs[-2:] == labels for signs, _, _ in branches)
        else:
            prob = sum(
                p
                for signs, p, _ in branches
                if signs[-2] * signs[-1] == labels[0] * labels[1]
            )
            assert prob == (1 if repeats else Q(1, 2))


def test_turn_on_spanning_inputs_and_every_sign():
    # The four input directions span the one-tip table. The other tip
    # verifies that the discarded helper factors even with a spectator.
    for arm, axis, h, trigger in product(range(2), (X, Y, Z, (-1, 0, 0)), SIGNS, SIGNS):
        tips = law.replace((Y, Y, law.scale(h, Z)), arm, axis)
        first, second, third = opportunity(0)[3 * arm : 3 * arm + 3]
        for s, p, a in step(play.initial(tips), first[1][0]):
            assert p == Q(1, 2)
            if arm == 0 and s != trigger:
                continue
            j = int(s > 0) + (2 if arm and trigger > 0 else 0)
            for tilt, p, b in step(a, second[1][j]):
                assert p == Q(1, 2)
                for reset, p, c in step(b, third[1][0]):
                    cosine, sine = ANGLES[arm] if trigger > 0 else (1, 0)
                    assert p == Q(1 + tilt * reset * cosine, 2)
                    x, y, z = axis
                    rotated = (
                        h * tilt * (cosine * x - sine * y),
                        h * tilt * (sine * x + cosine * y),
                        z,
                    )
                    new = law.replace(
                        law.replace(tips, arm, rotated), 2, law.scale(reset, Z)
                    )
                    assert c == play.initial(new)


def test_reader_does_not_need_trigger_labels():
    for axis in (X, Y):
        args = (20, 389000000, (X, X, Z), schedule(axis))
        signs, digest = delivered(*args, False)
        assert delivered(*args, True) == (signs, digest)
        erased = tuple(-s if i < 24 and i % 3 == 0 else s for i, s in enumerate(signs))
        assert read(erased) == read(signs)


def test_scores_and_control():
    data = dict(map(json.loads, (HERE / "counts.jsonl").read_text().splitlines()))
    for size in (20, 80):
        controls = data[f"{size}/echo"]["counts"]
        assert sum(r[-1] for r in controls) == 56 * 32
        assert all(ok for _, repeats, ok, n in controls if repeats and n)
        assert any(n and not ok and repeats == 0 for _, repeats, ok, n in controls)
        rows = data[f"{size}/hands"]["counts"]
        assert all(sum(r[-1] for r in rows if r[1] == axis) == 1536 for axis in (0, 1))
        result, common = evaluate(rows)
        assert not all(common)
        assert sum(len(a) == 1 for _, a, _, _ in result) >= 2
        for k, (_, a, _, b) in enumerate(result):
            assert k in a and k in b
