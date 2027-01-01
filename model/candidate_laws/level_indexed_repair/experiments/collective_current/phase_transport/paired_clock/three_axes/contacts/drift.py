"""Receipt clocks with independently varying gaps. See DRIFT.md."""

from fractions import Fraction as F
from itertools import pairwise
from pathlib import Path
from runpy import run_path


LAB = run_path(str(Path(__file__).with_name("receipts.py")))
S, C, R = (LAB[k] for k in "SCR")

# Test vectors for the lower bound. Their absolute size is immaterial.
FRONT = (1000000000, 1310853545, 1588520612, 1825971587,
         2017194998, 2157349699, 2242887437, 2271642679)
BACK = (1000000000, 1308322123, 1579787514, 1806748724,
        1982812031, 2103017556, 2163978990)
BOTH = (320034890, 464480233, 631599826, 789627235, 874356340,
        946498666, 980305316, 1000000000)
BOUNDS = {
    "C": (F("1.9746833"), FRONT + FRONT[-2::-1]),
    "R": (F("1.9718290"), BACK + BACK[::-1]),
    "CR": (F("2.7165368"), BOTH + BOTH[:0:-1]),
}
WIDTH = F(1, 10**7)


def required(q, v, arm):
    """The lower map in the proof evaluated on one positive vector."""
    if arm != "CR":
        spans = [v[1]/q, *v, v[-2]/q]
        return [(a+b)/q for a, b in zip(spans, spans[2:])]

    x, z = v[::2], v[1::2]
    y = [max(a, b)/q for a, b in zip(x, (*z, 0), strict=True)]
    u = [a+b for a, b in zip(y, z)]
    w = [a+b for a, b in zip(x[1:], y[1:], strict=True)]
    result = []
    for i in range(8):
        before = u[i-1] if i else u[0]/q
        after = u[i] if i < 7 else u[-1]/q
        result.append((before+after)/q)
        if i < 7:
            result.append(((w[i-1] if i else w[0]/q)+w[i])/q)
    return result


def split(length, wraps, i, q):
    """Place the middle receipt in proportion to the adjacent outer gaps."""
    before = wraps[i-1] if i else wraps[0]/q
    after = wraps[i] if i < 7 else wraps[-1]/q
    return length*before/(before+after)


def dates(arm, v, q, late):
    """Construct the 72 dates, using extra space at C when S hears it at 4."""
    e = F(1, 1000)
    if arm == "CR":
        x, z = v[::2], v[1::2]
        y = [max(a, b)/q for a, b in zip(x, (*z, 0), strict=True)]
    elif arm == "C":
        x = v[::2]
        y = [a/q for a in x]
        z = y[1:]
    else:
        z = v[::2]
        x = [a/q for a in (z[0], *z)]
        y = [*x[1:], x[-1]/q]

    u = [a+b+2*e for a, b in zip(y, z)]
    w = [a+b+2*e for a, b in zip(x[1:], y[1:], strict=True)]
    out = {}
    t = F(0)
    for i in range(8):
        a, b, d = t, t+x[i], t+x[i]+y[i]
        t = d+(z[i] if i < 7 else y[i])
        if "C" in arm:
            mid = split(x[i]-2*e, u, i, q)
            c = a+e, a+e+mid, b-e
        elif late:
            c = a+e, b, d-e
        else:
            c = a-(z[i-1] if i else x[0]), a+e, b-e
        if "R" in arm:
            if i < 7:
                mid = split(z[i]-2*e, w, i, q)
                r = d+e, d+e+mid, t-e
            else:
                r = tuple(d+e+j*w[-1]/q for j in range(3))
        else:
            r = b, d+e, t-e
        for reader, positions, ticks in (
            (S, (1, 3, 4), (a, b, d)), (C, (1, 2, 3), c), (R, (4, 5, 6), r)
        ):
            for j, time in zip(positions, ticks, strict=True):
                out[reader, 6*i+j] = time
    return out


def check():
    anchors = {}
    for arm, late in (("C", False), ("R", False), ("R", True), ("CR", False)):
        q, v = BOUNDS[arm]
        assert min(v) > 0
        assert all(r > a for r, a in zip(required(q, v, arm), v, strict=True))
        panel = anchors[arm, late] = dates(arm, v, q+WIDTH/2, late)
        for reader in S, C, R:
            times = [panel[x, i] for x, i in sorted(panel) if x == reader]
            gaps = [b-a for a, b in pairwise(times)]
            assert len(gaps) == 23 and min(gaps) > 0
            assert all(max(a, b) < (q+WIDTH)*min(a, b) for a, b in pairwise(gaps))

    checked = {}
    for (level, c, s, r), books, edges, _ in LAB["cases"]():
        arm = ("C" if c+s < 5 else "") + ("R" if r == 4 else "")
        if not arm:
            continue
        choices = anchors[arm, s == 4]
        assert len(books) == 85 and len(choices) == 72
        assert set(choices) == {(x, i) for x in (S, C, R)
                                for i, t in enumerate(books[x][:48], 1) if t >= 3}
        for k in range(8):
            for x, i, y, j in ((S, 2, C, c), (C, 5, S, s), (S, 6, R, r), (R, 9, S, 7)):
                if j+6*k <= 48:
                    assert (x, i+6*k, y, j+6*k) in edges
        LAB["verify_order"](books, edges, choices)
        checked[level, c, s, r] = arm
    assert len(checked) == 16
    return checked


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    print(check())
