"""Local receipt dates at 21 and 38, with independent algebra controls."""

from collections import Counter
from fractions import Fraction as Q
from itertools import product
from pathlib import Path
from runpy import run_path
from sys import argv


def dates(book, peer):
    """Date a signed entry by the number of receipts so far, including this entry."""
    k = 0
    incoming = []
    outgoing = []
    for w in book:
        k += w > 0
        if w == peer:
            incoming.append(k)
        if w == -peer:
            outgoing.append(k)
    return outgoing, incoming


def inspect(row, extra, panel):
    b = panel["BASE"]["decode"](row)
    left, back = dates(b[21], 38)
    right, there = dates(b[38], 21)
    assert len(left) == len(there) and len(right) == len(back)
    assert left[:2] == there[:2] == [1, 4] and right[:2] == back[:2] == [2, 5]
    obs = panel["inspect"](row, extra)
    position = panel["positions"]

    def sender(u, v):
        return dict(zip(position(obs[v][0], u), position(obs[u][1], v), strict=True))

    s21 = sender(21, 8)
    s38 = sender(38, 23)
    a = position(obs[21][1], 38)
    c = position(obs[38][1], 21)
    for k, i in enumerate((196, 200) if extra else (194, 198), 49):
        j = s21[i]
        z = s38[i - 2]
        assert (a[k], c[k]) == (j - 1, z + 1)
    assert [s[50] - s[49] for s in (left, there, right, back)] == [3] * 4
    same = {(a, 1) for a, b in zip(left, there, strict=True) if a == b}
    same |= {(a, -1) for a, b in zip(right, back, strict=True) if a == b}
    return same


def controls():
    # Scope control for the first three links. A physically varying clock
    # admits unit flights with immediate relaunch on the three links.
    # The triplet times are local registers in a shared calibration.
    t21 = (0, 4, 6)
    t38 = (1, 3, 7)
    assert [b - a for a, b in zip(t21, t38, strict=True)] == [1, -1, 1]
    assert (t38[2] - 3 * t38[1] + 2 * t38[0]) - (t21[2] - 3 * t21[1] + 2 * t21[0]) == 6
    # Any constant sender/receiver scale cancels in the late interval product.
    # On the tail Y=F/b, flight adds delta. Proper intervals are logarithms
    # of ratios divided by b. Compare ratios exactly before taking logs.
    tested = 0
    for q, k in product((Q(1), Q(1, 64), Q(1, 10**6)), range(17)):
        d = q * k / 8
        pairs = []
        for y, z, step in ((Q(10), Q(16), d), (Q(12), Q(19), 2 * q - d)):
            ratio = (z + step) / (y + step)
            assert ratio <= z / y
            assert (ratio < z / y) == (step > 0)
            pairs.append(ratio < z / y)
            for rate in (Q(1), Q(1, 2), Q(1, 8)):
                # Piecewise constant rate algebra check. This checks the
                # wait bound only, independently of the linear-tail test.
                lag = 1 - q + step * (1 - rate)
                assert 0 <= 1 - q <= lag <= 1 - q + 2 * q
                assert step * rate + lag == step + 1 - q
        assert any(pairs)
        tested += 1
    assert tested == 51


def check(law=None):
    if not __debug__:
        raise RuntimeError("Enable assertions")
    if law is None:
        law = next(
            p
            for p in Path(__file__).resolve().parents
            if p.name == "level_indexed_repair"
        )
    panel = run_path(str(Path(law) / "openRSI/clock/returns/unequal.py"))
    t = panel["T"]
    total = Counter()
    common = None
    for rows, extra in (
        (t["records"](), False),
        (panel["C"]["records"](), False),
        (panel["U"]["records"](t), False),
        (panel["STATIC"]["MENU"]["PANEL"]["records"](), True),
    ):
        keys = {tuple(row[:6]) for row in rows}
        assert len(keys) == len(rows)
        for row in rows:
            assert (not row[0], *row[1:6]) in keys
            same = inspect(row, extra, panel)
            common = same if common is None else common & same
            total[extra, row[0]] += 1
    assert total == {
        (False, False): 352,
        (False, True): 352,
        (True, False): 144,
        (True, True): 144,
    }
    early = {(k + 1, 1) for k in range(0, 30, 3)} | {
        (k + 2, -1) for k in range(0, 30, 3)
    }
    assert {pair for pair in common if pair[0] <= 29} == early
    assert (84, 1) in common and len(common) == 41
    signs = [v for _, v in sorted(common)]
    assert sum(a != b for a, b in zip(signs, signs[1:])) == 20
    print(dict(total), len(common), "common links, 20 switches. All late gaps 3.")
    controls()


if __name__ == "__main__":
    check(*argv[1:])
