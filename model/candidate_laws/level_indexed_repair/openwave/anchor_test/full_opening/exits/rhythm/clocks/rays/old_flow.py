"""Check the full signed counts and disjoint slope intervals on the other supply."""

from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
F = run_path(str(HERE.parents[1] / "second_flow" / "read.py"))


def check():
    a, b = F["coefficients"]()
    count = 0
    for flip, cold, rows in F["archive"]():
        slots, _, _ = F["X"]["initial"](1744, flip, cold)
        for i, lower, upper in (
            (2, 0, Q(21, 52)),
            (33, Q(6, 13), Q(6, 13)),
            (32, Q(7, 13), Q(7, 13)),
        ):
            payers = [i] * 3 + [j for j in slots[i] if j < 38]
            slopes = [Q(b[j], a[j]) for j in payers]
            assert (min(slopes), max(slopes)) == (lower, upper)
        assert Q(21, 52) < Q(6, 13) < Q(7, 13)
        seen = set()
        for pair, k, m, (_, pages) in rows:
            t = F["TABLE"][k, m][0]
            s = min(Q(26, 51), Q(k, m)) if m else Q(26, 51)
            turns = F["blind"](pages, slots, a, b)
            assert all(91 * turns[i] == (a[i] + s * b[i]) * t for i in F["V"])
            seen.add((pair, s))
            count += 1
        assert len(seen) == 12
    assert count == 28
    print(
        "Checked 28 complete comparisons, six effective strengths and three disjoint slope intervals"
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    check()
