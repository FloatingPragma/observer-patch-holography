"""Independent exact counts. No repair samples or statistical estimates."""

from collections import Counter
from fractions import Fraction
from itertools import permutations, product
import json

from flint import arb, ctx

from . import support


def test_tail_certificates():
    generated = support.report()
    stored = json.loads(support.OUT.read_bytes())
    with ctx.workprec(160):
        for label in ("launch_1", "launch_12", "upper_tail_12", "union_18_two_sided"):
            assert arb(stored[label]).overlaps(arb(generated[label]))
        for label, cuts in (
            ("request", ("6.9263e-6", "7.9275e-5")),
            ("reply", ("2.8777e-11", "3.7844e-9")),
        ):
            assert stored[label]["blocks"] == generated[label]["blocks"]
            assert stored[label]["fair_bits"] == generated[label]["fair_bits"]
            for ballot, floor in zip(("random", "fixed"), cuts, strict=True):
                saved = stored[label][ballot]
                current = generated[label][ballot]
                assert saved["rank_and_side_mass"] == current["rank_and_side_mass"]
                assert arb(saved["gap_lower_bound"]) > arb(floor)
                for key in current.keys() - {"rank_and_side_mass"}:
                    assert arb(current[key]) > 0
                    assert arb(current[key]).overlaps(arb(saved[key]))


def test_counts():
    # Read the actual tie comparisons as descending pairs at the shared
    # home. Use explicit order patterns, independently of support.brakes.
    for x, y, z in permutations(range(3)):
        assert (sorted([x, y], reverse=True) > sorted([y, z], reverse=True)) == (x > z)
    a = Counter(
        int(x > r > y) + int(y > s > z)
        for x, y, z, r, s in permutations(range(5))
        if x > y > z
    )
    b = Counter(
        int(s > x) + int(x > t > y) for x, y, s, t in permutations(range(4)) if x > y
    )
    c = Counter(
        int(s > x) + int(x > t > y) + int(t > z) + int(z > s > u)
        for x, y, z, u, s, t in permutations(range(6))
        if x > y and z > u
    )
    assert a == {0: 11, 1: 8, 2: 1}
    assert b == {0: 5, 1: 6, 2: 1}
    assert c == {0: 32, 1: 70, 2: 64, 3: 14}
    assert support.count(False)[0] == dict(
        random=Fraction(671, 15360), fixed=Fraction(1, 2)
    )
    assert support.count(True)[0] == dict(
        random=Fraction(420473, 221184000), fixed=Fraction(1, 4)
    )


def test_coupling():
    # Independently check all binary combinations, including failures.
    for r, off, on, success, bad in product((0, 1), repeat=5):
        if not r and off != on:
            continue
        if not bad and ((r and off) or (success and not (r and on))):
            continue
        assert on - off >= success - 2 * bad
