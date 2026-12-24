from fractions import Fraction
from hashlib import sha256
from itertools import product
import json
from math import prod

from . import bell, memory
from .screen import Screen


def test_exact_branch_tables_and_diagonal_bound():
    s = Screen(0)
    (k,) = (k for k, j in enumerate(s.across[0]) if j == 1)
    assert bell.PREP[2] == bell.PREP[5] == "XYZ"[k] + "XYZ"[s.back[0, k]]
    row = bell.exact()
    assert row == tuple(Fraction(a, 25) for a in (-12, -20, -16, 15))
    assert bell.contrast(row) == Fraction(63, 25)
    for a, b, c, d in product(bell.SIGNS, repeat=4):
        assert abs(bell.contrast((a * c, a * d, b * c, b * d))) == 2


def test_all_nine_pairs_have_one_preparation_and_complete_local_channels():
    moments = {
        "II": 25,
        "YI": -12,
        "ZI": 9,
        "IY": 15,
        "XZ": 20,
        "YX": -12,
        "YY": -20,
        "ZX": -16,
        "ZY": 15,
    }
    for tag in product(bell.SIGNS, repeat=6):
        prepared, _ = bell.prepare(tag)
        x, y = bell.frames(tag)
        assert prod(x.values()) == prod(y.values()) == 1
        for a, b in product("IXYZ", repeat=2):
            assert memory.reading(prepared, a + b) * x.get(a, 1) * y.get(
                b, 1
            ) == Fraction(moments.get(a + b, 0), 25)
        for a, b in product("XYZ", repeat=2):
            left, right = a + "I", "I" + b
            for w, v in product(bell.SIGNS, repeat=2):
                assert memory.check(memory.check(prepared, left, w), right, v) == (
                    memory.check(memory.check(prepared, right, v), left, w)
                )
            for own, other in ((left, right), (right, left)):
                p = sum(
                    memory.chance(prepared, own, w)
                    * memory.chance(memory.check(prepared, own, w), other)
                    for w in bell.SIGNS
                )
                assert p == memory.chance(prepared, other)


def test_delivered_comparisons_and_controls():
    assert (
        sha256(bell.TAPE.read_bytes()).hexdigest()
        == "08097aabeb7e9e8da80f1ac50dcb09fd2038238399741c7c61ec57a0fc2069a6"
    )
    tape = json.loads(bell.TAPE.read_text())
    assert tape["source"] == bell.ARCHIVE
    signed = ("321/signed", "881/signed")
    control = ("321/control", "881/control")
    for order, expected in (
        ("01", (-356, -636, -482, 464)),
        ("10", (-380, -614, -474, 452)),
    ):
        assert bell.observed(tape, signed, (order,)) == [(v, 768) for v in expected]
    assert bell.observed(tape, signed, orient=False) == [
        (v, 1536) for v in (18, 0, 0, 24)
    ]
    assert bell.observed(tape, control) == [(v, 1536) for v in (18, 58, 60, -1536)]


def test_communication_control_recovers_every_terminal_probability():
    prepared, _ = bell.prepare((1,) * 6)
    expected = {pair: bell.joint(prepared, pair, False) for pair in bell.PAIRS}
    goal = dict(zip(bell.PAIRS, (-1, -1, -1, 1)))
    local = []
    for a, b, c, d in product(bell.SIGNS, repeat=4):
        table = dict(zip(bell.PAIRS, ((a, c), (a, d), (b, c), (b, d))))
        lost = [pair for pair in bell.PAIRS if prod(table[pair]) != goal[pair]]
        if len(lost) == 1:
            key = lost[0]
            local.append((expected[key][table[key]], table))
    share = Fraction(13, 50)
    assert sum(p for p, _ in local) == 1 - share
    for pair in bell.PAIRS:
        for reply in product(bell.SIGNS, repeat=2):
            mass = sum(p for p, table in local if table[pair] == reply)
            if prod(reply) == goal[pair]:
                mass += share / 2
            assert mass == expected[pair][reply]
