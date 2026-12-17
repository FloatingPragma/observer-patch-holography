"""Independent charge, entropy and phase checks on the three split pairs."""

from fractions import Fraction as F
from itertools import combinations
import json
from math import pi, prod

from . import q_summary as s, q_union as union


def test_three_native_variations_and_phase():
    sector, homes, _ = union.apparatus()
    assert union.PAIRS == ("AJ", "DL", "BC")
    for i, j in s.AXES:
        for sign, phase in ((1, 1), (-1, 1), (1, 1j)):
            _, sharp = union.trial(sector, homes, sign * pi / 12, (i, j), phase)
            assert len(sharp) == 8
            for sites, rate in sharp.items():
                w = tuple(int(x in sites) for x in "ADB")
                assert sum(-3 if bit else 1 for bit in w) == 3 - 4 * sum(w)
                change = sign * (1 if w[i] == w[j] else -1) if phase == 1 else 0
                assert abs(rate - (2 + change) / 16) < 1e-13


def test_all_minimizers_and_unique_charge_report():
    data = s.report()
    assert data == json.loads(s.OUT.read_bytes())
    assert data["counts"] == dict(all=4140, charge_preserving=25, exact=0)
    assert data["exp_four_minimax_error"] == "16/9"
    winners = data["minimizers"]
    assert len(winners) == 11
    middle = {f"{w:03b}" for w in range(1, 7)}
    expected = {("000 111", " ".join(sorted(middle)))}
    for group in combinations(sorted(middle), 3):
        if "001" in group:
            expected.add(
                ("000", " ".join(group), " ".join(sorted(middle - set(group))), "111")
            )
    assert {tuple(r["bins"]) for r in winners} == expected
    assert all(r["exp_four_slopes"] == ["9"] * 3 for r in winners)
    assert [r["bins"] for r in winners if r["charge_preserving"]] == [
        ["000", "001 010 100", "011 101 110", "111"]
    ]


def test_count_projectors_and_two_controls():
    # In each middle count sector the sum of the three signed score
    # operators is -I, even in a nondiagonal projective basis.
    for w in s.WORDS:
        assert sum(1 if w[i] == w[j] else -1 for i, j in s.AXES) == (
            3 if sum(w) in (0, 3) else -1
        )
    ranks = ((3,), (1, 2), (1, 1, 1))
    assert max(prod(r**r for r in a + b) for a in ranks for b in ranks) == 3**6
    # Retain the A+D count and the B bit. One direction works exactly.
    labels = [(x + y, z) for x, y, z in s.WORDS]
    sizes = [labels.count(label) for label in labels]
    for k, (i, j) in enumerate(s.AXES):
        powers = [1 if w[i] != w[j] else -1 for w in s.WORDS]
        assert prod(F(n) ** e for n, e in zip(sizes, powers, strict=True)) == (
            16 if k == 0 else 1
        )
        # Count plus independent uniform 4-way or 3-way noise.
        per_label = [F((1, 3, 3, 1)[sum(w)], (4, 3, 3, 4)[sum(w)]) for w in s.WORDS]
        assert prod(x**e for x, e in zip(per_label, powers, strict=True)) == 16
