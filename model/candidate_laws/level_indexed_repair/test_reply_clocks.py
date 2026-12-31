"""Cross-check interval transfer and the geometry control from local reply marks."""

from collections import Counter
from itertools import combinations
from pathlib import Path
from runpy import run_path

import pytest

HERE = (Path(__file__).parent / "experiments/source_cone_geometry"
        / "arrivals/reciprocity/replies")
R = run_path(str(HERE / "read.py"))


def test_reply_clocks():
    (old, new), calls = R["check"]()
    for unit in ("credits", "intakes"):
        for criterion in ("shift", "affine"):
            assert old["pair", unit, criterion] == 10
            assert new["pair", unit, criterion] == 50
        for tag in ("pair", "other"):
            assert new[tag, unit, "merge"] == 0
    assert old["pair", "credits", "merge"] == 10
    assert old["pair", "intakes", "merge"] == 16

    def other(result, unit):
        return [result["other", unit, k] for k in ("shift", "affine", "merge")]

    assert other(old, "credits") == [48417, 48452, 1408]
    assert other(old, "intakes") == [54438, 54438, 1990]
    assert other(new, "credits") == [62925, 63675, 0]
    assert other(new, "intakes") == [63675, 63675, 0]
    assert calls[0] == dict(start=14, prompt=15, all=12, reply=14,
                            two_clocks=14, three_clocks=13)
    for result in calls[1:]:
        assert result == dict(start=18, prompt=18, all=18, reply=18,
                              two_clocks=18, three_clocks=14)


def test_opening_budget_from_each_register():
    row = R["load"]("balanced")[0]
    missing = Counter()
    budget = 0
    for key, (doors, _, _) in row["contacts"].items():
        odd = int(key) % 2
        income = sum(str(h) in row["contacts"] for h in doors)
        missing[odd] += 3-income
        # Work backwards from the last required purchase and retained unit.
        need = 1
        for _ in range(128):
            need += 3
            if _ < 127 or odd:
                need -= income
        budget += need
    assert missing == {0: 15, 1: 15}
    assert budget == 4*2550 and budget + sum(missing.values()) == 10230


def direct_dates(text, launch):
    """Use one caller's three incoming ticket streams. No routing graph or clock origin."""
    counts = [0, 0, 0]
    answers = {}
    for value in bytes.fromhex(text):
        side = value % 8
        if side >= 3:
            counts[side-3] += 1
            for bit in (16, 32, 64, 128):
                if value & bit:
                    answers.setdefault(bit, max(counts)-launch)
    return tuple(answers[bit] for bit in (16, 32, 64, 128))


def test_range_from_payments_alone():
    for row in R["load"]("radar")[1:]:
        ranges = {}
        for case, arm in row["arms"].items():
            u, v = map(int, case.split("/"))
            p, q, r, s = direct_dates(arm["words"][str(u)], row["at"]//3)
            assert q-p == 1 and (r, s) == (p+3, p+7)
            ranges[u, v] = p
        assert all(ranges[v, u] == d for (u, v), d in ranges.items())
        leaves = (368, 826, 2174)
        assert [ranges[492, h] for h in leaves] == [14]*3
        assert [ranges[i, j] for i, j in combinations(leaves, 2)] == [28]*3
        assert [ranges[key] for key in R["SHORT"]] == [2]*3
        # Independent squared-distance check, allowing one tick on every datum.
        # Each leaf cost is <= 3. Write the two costs as 3-x and 3-y.
        # (21+x+y)^2 - [(12+x)^2+(12+y)^2+(12+x)(12+y)]
        # = 9+6(x+y)+xy > 0. Check every coefficient of this bilinear form.
        for x, y in ((0, 0), (1, 0), (0, 1), (1, 1)):
            a, b = 12+x, 12+y
            assert (21+x+y)**2 - (a*a+b*b+a*b) == 9+6*(x+y)+x*y


def test_reject_a_wrong_copy_and_a_merged_anchor():
    assert not R["affine"]([86, 86, 92, 104])
    row = R["load"]("radar")[1]
    sites = {int(h): page for h, page in row["contacts"].items()}
    words = row["arms"]["492/368"]["words"]
    R["payloads"](sites, words, 492)
    word = bytearray.fromhex(words["492"])
    word[0] ^= 16
    words["492"] = word.hex()
    with pytest.raises(AssertionError):
        R["payloads"](sites, words, 492)
