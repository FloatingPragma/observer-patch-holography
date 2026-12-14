"""Exact support after three matched visits. Every amplitude is a Gaussian integer
over a common denominator. Integer pairs preserve destructive interference."""

from collections import defaultdict
from itertools import combinations, product

from . import six_radii

A, B = (1, 3), (0, 2, 4)
SPECTATORS = (0, 1, 2, 4, 5)
WORDS = tuple(product(range(3), repeat=6))


def propagate(word, visits=A + B + A, stay=1, move=1):
    amplitudes = {word: (1, 0)}
    for j in visits:
        next_row = defaultdict(lambda: [0, 0])
        for v, (re, im) in amplitudes.items():
            w = v[:j] + (v[j + 1], v[j]) + v[j + 2 :]
            next_row[v][0] += stay * re
            next_row[v][1] += stay * im
            next_row[w][0] -= move * im
            next_row[w][1] += move * re
        amplitudes = {v: (a, b) for v, (a, b) in next_row.items() if a or b}
    assert sum(a * a + b * b for a, b in amplitudes.values()) == (
        stay * stay + move * move
    ) ** len(visits)
    return amplitudes


def test_product_words_and_all_joint_detectors():
    assert six_radii.PATH == (288, 291, 290, 481, 483, 480)
    table = {w: propagate(w) for w in WORDS}
    for sender in (1, 2, 3, 4):
        check_sender(table, sender)


def check_sender(table, sender):
    def visible(word):
        return word[:sender] + word[sender + 1 :]

    successful = set()
    for spectator in product(range(3), repeat=5):
        outputs = [
            table[spectator[:sender] + (y,) + spectator[sender:]] for y in range(3)
        ]
        colour_sets = [{visible(v) for v in row} for row in outputs]
        tail = spectator if sender >= 3 else spectator[::-1]
        allowed = tail[1:] == (tail[1],) * 4
        # In fact every distinct pair overlaps on every bad spectator word.
        for a, b in combinations(colour_sets, 2):
            assert a.isdisjoint(b) == allowed
        if allowed:
            successful.add(spectator)
            a, b = tail[:2]
            for y, row in enumerate(outputs):
                for v in row:
                    assert v[sender] == b
                    assert sorted(visible(v)) == sorted([a, b, b, b, y])
            continue
        # Compare the receiver vectors in which the sender retains its input.
        vectors = [
            {visible(v): amp for v, amp in out.items() if v[sender] == y}
            for y, out in enumerate(outputs)
        ]
        assert any(overlap(a, b) != (0, 0) for a, b in combinations(vectors, 2))
    assert len(successful) == 9


def overlap(a, b):
    z = w = 0
    for v, (r, s) in a.items():
        t, u = b.get(v, (0, 0))
        z += r * t + s * u
        w += r * u - s * t
    return z, w


def test_unknown_spectator_and_local_decoder():
    # Exchange the roles of two possible input letters at 0 and 3.
    for b in range(3):
        for x, y in combinations(range(3), 2):
            left = propagate((x, b, b, y, b, b))
            right = propagate((y, b, b, x, b, b))
            assert set(left) & set(right)
        for a, y in product(range(3), repeat=2):
            word = (a, b, b, y, b, b)
            # The joint terminal measurement on 1,2 cancels only the final
            # 12 half exchange. All seven physical gates remain in the trial.
            out = propagate(word)
            decoded = propagate(word, A + B + (3,))
            raw = defaultdict(lambda: [0, 0])
            for v, (r, s) in out.items():
                w = v[:1] + (v[2], v[1]) + v[3:]
                raw[v][0] += r
                raw[v][1] += s
                raw[w][0] += s
                raw[w][1] -= r
            assert {v: (r, s) for v, (r, s) in raw.items() if r or s} == {
                v: (2 * r, 2 * s) for v, (r, s) in decoded.items()
            }
            for v in decoded:
                assert sorted(v[k] for k in (2, 4, 5)) == sorted([b, b, y])


def test_early_stop_and_changed_rotation():
    for turns, stay, move, num, den in (
        (A + B, 1, 1, 1, 4),
        (A + B + A, 1, 1, 0, 1),
        (A + B + A, 3, 4, 441, 15625),
    ):
        out = propagate((0, 0, 0, 1, 0, 0), turns, stay, move)
        amplitudes = out.get((0, 0, 0, 1, 0, 0), (0, 0))
        assert den * sum(x * x for x in amplitudes) == num * (stay**2 + move**2) ** len(
            turns
        )
        if (num, den) == (0, 1):
            weights = [
                sum(x * x for x in out[tuple(int(i == k) for i in range(6))])
                for k in SPECTATORS
                if k != 0
            ]
            assert weights == [16, 16, 64, 32]
