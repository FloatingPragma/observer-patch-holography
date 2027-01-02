"""Two preparations, one station's turns and an independent release. See TWO_SIGHTS.md."""

from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent


def readings(t, m, x):
    # Length unit r_A on this trial. In all controls x>=0, so F^2
    # is concave on the band. A small enough oblique launch can cross.
    assert t > 0 and m >= 0 and x >= 0
    a = 1 - 2 * m - x
    b = 1 - 2 * m / t - x * t * t
    assert min(a, b) > 0
    c = (1 - 3 * x) / a
    q = b / (a * t * t)
    turn = (1 - 3 * m / t) / b
    release = (m / t**3 - x) / a
    assert (1 - turn) * q == release
    return c, q, b / a, turn, release


def infer(t, c, q):
    # t here is the candidate positive cube root, verified independently.
    assert t > 0 and t != 1 and c != 0
    H = (q * t**3 - 1) / c
    assert 3 * H != t**3 - 1
    x = (H - t + 1) / (3 * H - t**3 + 1)
    m = (1 - x - (1 - 3 * x) / c) / 2
    assert readings(t, m, x)[:2] == (c, q)
    return m, x


def intercept(first, last):
    c, q = first[:2]
    d, w = last[:2]
    assert c != d
    return (q * d - w * c) / (d - c)


def paired():
    for t in [Q(1, 2), Q(1), Q(3, 2), Q(2), Q(3)]:
        x = 1 / (1 + t + t * t)
        pair = [readings(t, m, x) for m in (Q(0), Q(1, 12))]
        for c, q, k2, p, j in pair:
            assert k2 == 1 / t and q == k2**3
            if t > 1:
                assert c > 0 and (2 * p - 3) / c == t * (2 * t + 1) / (t + 2)
                assert p >= (1 + t + t * t) / (t + 1) > Q(3, 2)
                assert j / q <= -t * t / (1 + t) < -Q(1, 2)
        if t != 1:
            assert intercept(*pair) == 1 / t**3
        else:
            assert pair[0][:2] == pair[1][:2] == (0, 1)


def example(r):
    # Synthetic observations at 19 and two matched oblique bearings.
    return Q(r - 60, 60), Q(r, 480)


def check():
    # Only the labels come from the signed record. Reserve the middle
    # label for prediction from 3's reading, before checking the totals.
    news = run_path(str(HERE / "news.py"))
    S = news["S"]
    read = S["S"]["T"]["READ"]
    panels = read(HERE / "seven.json.gz", S["DIGEST"])
    traces = read(HERE / "news.json.gz", news["DIGEST"])
    for rev, (key, *runs), (other, *measurements) in zip(
        (False, True), panels, traces, strict=True
    ):
        assert key == other == [rev, 0, 0, 0, 113, 118]
        labels = [news["predict"](m) for m in measurements]
        assert labels == [150, 147, 147, 144, 144, 144, 144]
        assert len(runs) == 7
        for r, ((_, start, *laps), _) in zip(labels, runs, strict=True):
            assert start == [121, 122] and len(laps) == 104
            assert all(tuple(map(len, m)) == (198, r) for _, m in laps)
    t = Q(2)
    first, last = example(150), example(144)
    assert intercept(first, last) == 1 / t**3
    slope = (first[1] - last[1]) / (first[0] - last[0])
    assert slope == Q(1, 8)
    for r in set(labels):
        q = first[1] * Q(r, 150)
        c = (q - 1 / t**3) / slope
        assert (c, q) == example(r)
        m, x = infer(t, c, q)
        assert x == 0
        true = readings(t, m, x)
        other_t = Q(3, 2)
        v, y = infer(other_t, c, q)
        other = readings(other_t, v, y)
        assert true[:2] == other[:2]
        assert true[2] / other[2] == Q(16, 9)
        assert true[-1] > 0 > other[-1]
        if r == 147:
            assert true[2:] == (Q(49, 40), Q(89, 98), Q(9, 320))
            assert other[2:] == (Q(441, 640), Q(8020, 3087), -Q(4933, 10080))
    assert len({infer(other_t, *example(r))[1] for r in labels}) == 3
    paired()
    print(
        "Seven labels at both priorities. Synthetic inward and outward controls passed."
    )
    return True


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    check()
