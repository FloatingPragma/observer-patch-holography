"""Exact controls for the two release and light tests."""

from fractions import Fraction as F
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
H = run_path(str(HERE / "headline.py"))
DIGEST = "524cd66d2fde74619ebc322d0f2f0a3bbd6e9504af5a5c301a29a76c96b2619a"
Q = F(17, 9)


def archived():
    total = pairs = 0
    data = H["R"]["read"](HERE / "records.json.gz", DIGEST)
    assert [k for k, *_ in data] == [
        [r, 0, 0, c, 113, 118] for r in (False, True) for c in (0, 1)
    ]
    for key, *rows in data:
        assert [p for p, *_ in rows] == list(H["exposures"]())
        readings = {}
        for params, _, words in rows:
            labels, counts = H["observe"](key[0], words)
            assert labels == params[:4]
            x, y, h, k = labels
            readings[x, bool(h), bool(k), params[-1]] = counts[:2]
            total += 1
        assert len(readings) == 48
        for (x, h, k, mode), ends in readings.items():
            if x != 104:
                continue
            other = readings[936, h, k, mode]
            assert ends == other[::-1] == (108, 204)
            for i in (0, 1):
                a, b = (ends, other) if i == 0 else (other, ends)
                assert F(a[1 - i] * b[i], a[i] * b[1 - i]) == Q**2
            pairs += 1
    assert (total, pairs) == (192, 32)
    print("Exposures", total, "matched endpoint pairs", pairs, "factor", Q)


def ceiling(q):
    return 27 * (q - 1) ** 2 / (4 * q**3)


def trial(q, k, x):
    c = k - 1 - x * (k**3 - 1)
    h = 1 - x
    assert c > 0 and h > 0
    d = 1 / (q / h + (q - 1) / c)
    assert 0 < d < h
    ratios = []
    for lapse in (d, h):
        other = 1 - (h - lapse) / k - x * k * k
        assert other > 0 and k * other == lapse + c
        ratios.append(other / lapse)
        assert k * ratios[-1] > 1 and 1 / (k * ratios[-1]) < 1
    assert ratios[0] == q * ratios[1]
    w = 1 - 3 * x
    assert (w > d) == (k > 1)
    release = (w - d) ** 2 / (4 * d)
    peak = 3 * (h - d) / 2
    y = sorted([F(1), k, peak])[1]
    u = (y - (h - d)) / y**3 - x
    assert y**3 * u == d + (y - 1) * (1 - x * (1 + y + y * y))
    if k > 1:
        floor, cap = (q - 1) ** 2 / (4 * q), ceiling(q)
    else:
        floor, cap = q - 1, 1 / q
    assert release > floor and d / u < cap
    return release - floor, cap - d / u


def extremes():
    for rev in (False, True):
        for cmd in (0, 1):
            for lane in (False, True):
                for x in (0, 1040):
                    params = [x, 1040 - x, 0, 0, -1]
                    hands, words = H["regenerate"](lane, rev, cmd, params)
                    assert hands == list(H["S"]["START"][cmd])
                    labels, counts = H["observe"](rev, words)
                    assert labels == params[:4]
                    assert counts[:2] == ((216, 96) if x else (96, 216))
    factor = F(216, 96)
    assert factor == F(9, 4) and (factor - 1 / factor) / 2 == F(65, 72)
    assert ceiling(factor**2) == F(16900, 19683)
    lower = factor * F(99, 101) ** 2
    assert lower**2 > 3 and max(ceiling(lower**2), 1 / lower**2) < F(945, 1000) ** 2
    print("Complete transfer factor", factor)
    return factor**2, lower**2


def check():
    archived()
    assert (Q - 1 / Q) / 2 == F(104, 153)
    assert ceiling(Q**2) == F(23654592, 24137569) < F(989945, 10**6) ** 2
    lower = Q * F(99, 101) ** 2
    assert lower**2 > 3 and max(ceiling(lower**2), 1 / lower**2) < F(997, 1000) ** 2
    for q in (Q**2, lower**2, *extremes()):
        for k, x in [
            (F(101, 100), F(-3)),
            (F(2), F(-1)),
            (F(3, 2), F(1, 10)),
            (F(3, 4), F(1, 2)),
        ]:
            trial(q, k, x)
        for inner in (False, True):
            prev = None
            for i in range(1, 10):
                t = 1 + F(1, 10**i)
                k, x = (F(10**i), F(0)) if inner else (1 / t, t * t / 3)
                gaps = trial(q, k, x)
                assert prev is None or all(
                    a < b for a, b in zip(gaps, prev, strict=True)
                )
                prev = gaps
            assert max(prev) < F(1, 10**7)
        print("Squared factor", q, "inner and outer limits checked")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
