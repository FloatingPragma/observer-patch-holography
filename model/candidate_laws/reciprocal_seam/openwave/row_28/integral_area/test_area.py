from fractions import Fraction as Q
import json
import pytest
from . import read, star


def test_panel():
    receipt = json.loads((read.HERE / "record.json").read_text())
    assert receipt == read.record()
    native, control = receipt["level2"]
    for row, h in [(native, 960), (control, 951)]:
        lo, hi = map(Q, row["interval"])
        assert lo < 6 - Q(36, h) < hi
        assert lo > 6 - Q(36, h - 1) and hi < 6 - Q(36, h + 1)
        assert row["area_and_height"] == [[h, 6]]
    assert Q(native["interval"][0]) > Q(control["interval"][1])
    assert any(
        len(read.compatible(*read.interval(row["readings"][:-1], read.DIGITS))) > 1
        for row in (native, control)
    )


def test_local_coverage():
    z = json.loads((read.HERE / "star.json").read_text())
    assert z == star.record()
    for row in [z["level2"], z["level202"]]:
        e = tuple(sorted(row["launch"]))
        first = {tuple(k): Q(v) for k, v in row["first"]}
        a, b, rim, _ = star.read(e, 1, first, Q(row["second_on_source"]))
        assert len(rim) == 6 and a == 1 and b != 1
        # Suppress one channel. The measured second moment catches the loss.
        for j in first:
            if j != e:
                with pytest.raises(ValueError, match="unaccounted"):
                    star.read(
                        e,
                        1,
                        {k: v for k, v in first.items() if k != j},
                        Q(row["second_on_source"]),
                    )


def test_polynomial_filter():
    for m in (Q(1, 25), Q(7, 10), Q(1), Q(4)):
        w, delta = read.weights(65)
        r = [Q(1), 1 - m]
        while len(r) < len(w):
            r.append((2 - m) * r[-1] - r[-2])
        assert abs(1 - m * sum(a * b for a, b in zip(r, w))) <= delta
    assert not read.positive_gap([-Q(1, 26), 1])
    assert not read.positive_gap([-Q(1, 25), 1])
    assert read.positive_gap([-Q(1, 24), 1])


def test_exact_aliases():
    j = 6 - Q(36, 990)
    # W divisible by nine. Three distinct integer profiles realize the same sum.
    assert read.compatible(j, j) == [[110, 2], [440, 4], [990, 6]]
    for h, y in read.compatible(j, j):
        signs = [1] * (3 + y // 2) + [-1] * (3 - y // 2) + [0] * (h - 6)
        assert sum(v * v for v in signs) - Q(sum(signs) ** 2, h) == j
    with pytest.raises(ValueError, match="small"):
        read.compatible(Q(35, 6), Q(35, 6))
