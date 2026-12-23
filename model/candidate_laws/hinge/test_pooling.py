"""Tests of blind cancellation and the asymmetric continuation control."""

from collections import Counter
from fractions import Fraction as F
from itertools import product
import json

import pytest

from . import bell, memory, pooling


def test_calibration_without_pricing(monkeypatch):
    def forbidden(*args):
        raise AssertionError("A supplied sampling probability was consulted")

    monkeypatch.setattr(memory, "chance", forbidden)
    pooling.calibration.cache_clear()
    assert pooling.calibration() == (F(16, 25), F(64, 125))
    s = memory.blank(5)
    for q in pooling.PREP + (pooling.HELPER,):
        s = memory.check(s, q, 1)
    assert pooling.fraction(s, pooling.CONTACT) == F(189, 250)
    aligned = memory.check(memory.check(memory.blank(5), "XIIII", 1), "IZIII", 1)
    with pytest.raises(ValueError, match="No matched weak"):
        pooling.fraction(aligned, pooling.CONTACT)


def test_forgetting_sign_conventions():
    # The four allowed sign conventions on each site preserve XY=Z
    # including its factor of i. Filtering on A leaves only I and A.
    choices = [dict(I=1, X=x, Y=y, Z=x*y) for x, y in product((-1, 1), repeat=2)]
    for a in ("XI", "XZ"):
        frames = [(f, g) for f, g in product(choices, repeat=2) if f[a[0]]*g[a[1]] == 1]
        for x, y in product(memory.AXES, repeat=2):
            total = sum(f[x]*g[y] for f, g in frames)
            assert total == len(frames) * int(x + y in ("II", a))


def test_two_books_discriminate_the_entropy_controls():
    tape = json.loads(bell.TAPE.read_text())
    assert tape["source"] == bell.ARCHIVE
    for seed, expected in ((321, (196, 115, 73)), (881, (189, 121, 74))):
        observed = Counter()
        for record in bytes.fromhex(tape["traces"][f"{seed}/signed"]["ZX10"]):
            *prefix, x, z = (2*int(c) - 1 for c in f"{record:08b}")
            left, right = bell.frames(prefix)
            observed[x * right["X"], z * left["Z"]] += 1
        fixed, negative, positive = expected
        assert observed == {(-1, 1): fixed, (1, -1): negative, (1, 1): positive}

def test_exact_higher_entropy_same_terminal_marginals():
    # Compare the two complete record laws at T.YY. Read the candidate's
    # probabilities from both actual orders and all 64 preparation signs.
    from math import prod

    baseline = (360, 10, 40, 90)
    rival = (344, 26, 56, 74)
    for prefix in product((-1, 1), repeat=6):
        state, _ = bell.prepare(prefix)
        left, right = bell.frames(prefix)
        for reverse in (False, True):
            joint = bell.joint(state, "YY", reverse)
            assert tuple(
                500 * joint[-i * left["Y"], j * right["Y"]]
                for i, j in product((1, -1), repeat=2)
            ) == baseline
    assert all(x > 0 for x in baseline + rival)
    assert sum(baseline) == sum(rival) == 500
    assert sum(baseline[:2]) == sum(rival[:2])
    assert sum(baseline[::2]) == sum(rival[::2])
    # Entropy is log(500) minus log(product of n**n) / 500.
    assert prod(n**n for n in rival) < prod(n**n for n in baseline)
