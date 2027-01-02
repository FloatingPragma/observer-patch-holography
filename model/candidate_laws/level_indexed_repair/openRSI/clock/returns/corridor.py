"""Range and integrated source tests on supported receipt clocks at 19 and 21."""

from bisect import bisect_left, bisect_right
from collections import Counter
from fractions import Fraction as Q
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

MENU = run_path(str(Path(__file__).with_name("menu.py")))
BASE = MENU["BASE"]


def legs(books, i, j):
    """The payer's preceding receipt count and the receiver's new one."""
    def marks(worker, contact):
        n = 0
        for w in books[worker]:
            n += w > 0
            if w == contact:
                yield n

    return list(zip(marks(i, -j), marks(j, i), strict=True))


def select(a, b, c, d):
    # a: 19 to 8. b: 8 to 19. c: 8 to 21. d: 21 to 8.
    into = [v for u, v in a]
    out = [u for u, v in b]
    forward, reverse = set(), set()
    for j, m in c:
        i = bisect_right(into, j)
        if i:
            forward.add((a[i-1][0], m))
    for m, j in d:
        i = bisect_left(out, j)
        if i < len(b):
            reverse.add((b[i][1], m))
    return min(((k, m) for k, m in forward
                if (k-1, m-2) in reverse and (k+1, m+1) in reverse),
               default=None)


def changed_grants():
    """Apply the same selection to the separate 12 grant-date controls."""
    folder = Path(__file__).resolve().parents[3] / "experiments/tidal_shape/registration/sky"
    grant = run_path(str(folder / "grant.py"))
    data = decompress((folder / "grant.jsonl.gz").read_bytes())
    assert sha256(data).hexdigest() == grant["DIGEST"]
    rows = [json.loads(line) for line in data.splitlines()]
    assert [tuple(row[:6]) for row in rows] == list(grant["cases"]())
    assert len(rows) == 12
    for row in rows:
        reverse, shift = row[:2]
        books = BASE["decode"](row)
        a, b = legs(books, 19, 8), legs(books, 8, 19)
        c, d = legs(books, 8, 21), legs(books, 21, 8)
        target = None if reverse else (22+2*shift, 34+3*shift)
        assert len(b) == 102 and select(a, b, c, d) == target
        if target:
            k = target[0]
            for j in (1, k-1, k+1, 101):
                assert min(v for h, v in a if h == j) <= next(v for v, h in b if h == j+1)
    print("12 grant settings, 6 selected at the original receipt numbers")


def variable():
    """Feasibility on three projected chains using one duration ratio at 21."""
    def limits(a, b, rho, fwd, before, after):
        return (a+fwd+before)/rho, b-fwd-after

    length, rho, eps = Q(167, 1000), Q(667, 333), Q(1, 1333)
    assert rho == 2*(1+eps)/(1-eps)
    unit = Q(1333, 2000)
    w = unit*(1-eps)
    assert w == Q(333, 500) and 2*unit*(1+eps) == rho*w
    for z in (-length, -length/2, Q(0), length/2, length):
        fwd, rev = length-z, length+z
        assert limits(1, 1, rho, fwd, rev, rev) == (w, w)
        x = fwd
        assert x-rho*w == -1-rev and x+w == 1-rev
        lo, hi = limits(1, 1, Q(2), fwd, rev, rev)
        assert lo > hi
    # An unknown common change of the time unit preserves feasibility.
    for rate in (Q(1, 5), Q(1), Q(99, 7)):
        for a in (Q(7, 8), Q(1), Q(9, 8)):
            for ratio in (Q(2), rho, Q(21, 10)):
                lo, hi = limits(a*rate, rate, ratio, length*rate, length*rate, length*rate)
                assert (lo <= hi) == (2*length <= (ratio-a)/(1+ratio))


def check():
    t, c, u = [BASE[k] for k in "TCU"]
    panels = (t["records"](), c["records"](), u["records"](t), MENU["PANEL"]["records"]())
    seen, narrow, bounds = Counter(), 0, set()
    for panel, rows in enumerate(panels):
        for row in rows:
            books = BASE["decode"](row)
            a, b = legs(books, 19, 8), legs(books, 8, 19)
            c8, d = legs(books, 8, 21), legs(books, 21, 8)
            pair, n = select(a, b, c8, d), len(b)
            seen[panel, pair] += 1
            assert n == (101 if panel == 3 else 102)
            if pair is None:
                continue
            k, m = pair
            if panel == 0 and k == 22:
                assert (22, 66) in a and (66, 34) in c8
                assert (100, 297) in a and (297, 151) in c8
                assert (32, 64) in d and (64, 21) in b
                assert (152, 299) in d and (299, 101) in b
                assert (35, 68) in d and (68, 23) in b
                narrow += 1
            # The two 19-to-19 causal chains each contain a single event at 8.
            for j in (1, k-1, k+1, n-1):
                first = min(v for h, v in a if h == j)
                last = next(v for v, h in b if h == j+1)
                assert first <= last
            h = n-1-k
            upper = Q(2, h*h-1)
            # Unknown constant of geodesic motion, independently constrained
            # by an early and a late pair of return windows.
            r = Q(501, 500)
            lower_rate = r*r*(r**(h-1)-r)/(1-r**(-h))
            upper_rate = Q(k-1, k-3)
            assert lower_rate > upper_rate + Q(1, 125)
            bounds.add(upper)
            for duration in (Q(3, 7), Q(1), Q(14, 5)):
                span, edges = h*duration, 2*duration
                assert duration*edges/(span**2-duration**2) == upper
            # exp(x) <= 1/(1-x). Exclude the proposed range even at the
            # upper endpoint, without any floating point comparisons.
            assert 0 < upper < 1 and Q(1, 6)/(1-upper) < Q(167, 1000)
    assert narrow == 96
    assert seen == {
        (0, None): 192, (0, (22, 34)): 96, (0, (36, 55)): 96,
        (1, None): 32, (1, (26, 40)): 16, (1, (40, 61)): 16,
        (2, None): 128, (2, (28, 43)): 64, (2, (44, 67)): 64,
        (3, None): 144, (3, (22, 34)): 36, (3, (30, 46)): 36,
        (3, (42, 64)): 36, (3, (56, 85)): 36,
    }
    assert min(bounds) == Q(1, 3120) and max(bounds) == Q(2, 1935)
    assert sum(seen.values()) == 992
    assert sum(n for (_, pair), n in seen.items() if pair) == 496
    # Flat geometry. P=1. Compare the limiting separation and a smaller one.
    for distance in (Q(1, 6), Q(1, 7)):
        period = Q(2, 3)
        date = distance
        assert date-2*period <= -1-distance
        assert date+period <= 1-distance
    print("992 settings, 496 three-path comparisons, 96 with all five")
    print("Bounds on log F from", min(bounds), "to", max(bounds))
    print("All 496 have incompatible free rates at L/P >= 167/1000")
    changed_grants()
    variable()


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
