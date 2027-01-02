"""Sharp conversion and return-price tests. All dates in the checks are integers."""
from collections import Counter
from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path

SOURCE = run_path(str(Path(__file__).with_name("records.py")))
R, COUNT = SOURCE["R"], SOURCE["COUNT"]
N = 2 * R - 1
PRICES = ((20, 19), (79, 77))


def evidence(trials, n):
    """Check every multiset, stop and reply used by the inequalities."""
    a = Counter({-10: 3, -38: 3, -40: 3, 10: 1, 38: 7, 40: 1})
    b = a + Counter({10: 1}) - Counter({38: 1})
    tail = Counter({-10: 1, -38: 1, -40: 1, 38: n})
    for x, row in enumerate(trials[:2]):
        # The denominator in the proposed three-stop reading is T.
        assert Counter(sum(row.steps[4:10], ())) == a + b
        assert 40 in row.steps[4]
        for i in range(1, COUNT, 3):
            word = row.steps[i]
            assert word.count(40) == 1 and word[-1] == -40
            if i == 1 or (i == COUNT - 2 and x == 0):
                assert Counter(word[word.index(40) + 1:]) == tail
            if i + 3 < COUNT:
                assert Counter(sum(row.steps[i + 1:i + 4], ())) == (a, b)[(i // 3 + x) % 2]


def boundary(trials, p, q, cost, origins, scale, clipped):
    """Weak order suffices at boundary points. Date each entry at 23."""
    for row, v2 in zip(trials, origins, strict=True):
        reply = 0
        t = v2 - sum(cost[k] for word in row.steps[:2] for k in word)
        for i, word in enumerate(row.steps[:COUNT]):
            mark = max(0, 3 * (i // 3) - int(clipped))
            receipt = scale * (p * i + q * mark)
            for k in word:
                t += cost[k]
                if k == 40:
                    assert i % 3 == 1 and t >= reply
            # This also checks the stronger completion-before-receipt convention.
            assert t <= receipt, (i, t, receipt, word, v2, cost)
            if i % 3 == 0:
                reply = receipt


def limits(trials, n, p, q):
    h = 3 * (p + q)
    blank = dict.fromkeys((10, 38, 40, -10, -38, -40), 0)
    # Check the limiting dates at both ends of each conversion interval.
    # Only the cost of the reply is nonzero at these four points.
    for clipped in (False, True):
        drop = q if clipped else 0
        low = max(-Q(p, R - 1), -Q(2 * (p + drop), N))
        high = Q(2 * (p - drop), N)
        assert low == (-Q(p, R - 1) if clipped else -Q(2 * p, N))
        for tau in (low, high):
            v = max(0, -drop - N * tau / 2)
            scale = 2 * N * (R - 1)
            z = (h + tau / 2) * scale
            assert z.denominator == (v * scale).denominator == 1
            cost = {**blank, 40: int(z)}
            boundary(trials, p, q, cost, [int(v * scale)] * 3, scale, clipped)

    # The two affine upper bounds on n*x cross at tau = -2q/N.
    # Check the slopes of the lower bound on z/(h+tau/2) on either side.
    weight = Q(8, n) - 3
    for intercept, slope in ((p, R - 1), (p - q, -Q(1, 2))):
        c = h - 3 * (p - q) - weight * intercept
        d = 2 - weight * slope
        assert (2 * h * d - c) * slope < 0
    scale = n * N
    x = N * (p - q) + q
    half = n * (N * h - q)
    z = half - 8 * x
    assert z > 0
    cost = {**blank, 38: x, 10: x, 40: z}
    boundary(trials[:2], p, q, cost, [n * x] * 2, scale, True)
    return Q(z, half)


def control(trials, n, p, q):
    """The extra control has different binding constraints in each priority."""
    h, length = 3 * (p + q), p - q
    a, _, yrow = trials
    # In Y, one less +38 and one less -10 in the first half than in O.
    first = Counter(sum(a.steps[2:5], ()))
    first.subtract(sum(yrow.steps[2:5], ()))
    assert first == Counter([38, -10])
    assert Counter(sum(yrow.steps[2:8], ())) == Counter(sum(a.steps[2:8], ()))
    tail = Counter({38: n, -10: 1, -38: 1, -40: 1})
    for i in (1, COUNT - 2):
        word = yrow.steps[i]
        assert Counter(word[word.index(40) + 1:]) == (tail if i > 1 else tail + Counter([10, -10]))
    assert yrow.steps[7] == yrow.steps[1]
    assert yrow.steps[7][-2:] == (-40, -10)
    # Use the issue rather than completion for the upper bound in Y.
    # See CONVERSION.md.
    if n == 1:
        tau = Q(9 * length - 4 * (length + p), 6 + 4 * (R - 2))
        x = (3 * length - 2 * tau) / 4
        y = length - tau - x
        s = 0
        assert x == (length + p + (R - 2) * tau) / 3
        # Coefficients of x <= b + m*tau - w*s on either side.
        for b, m, w in (
            (Q(length + p, 3), Q(R - 2, 3), Q(2, 3)),
            (Q(3 * length, 4), -Q(1, 2), Q(3, 4)),
        ):
            assert 5 * w > Q(3, 2)
            c, d = h - Q(3 * length, 2) - 5 * b, 2 - 5 * m
            assert (2 * h * d - c) * m < 0
            assert c + d * tau == h + tau / 2 - (13 * x + 3 * y) / 2
    else:
        tau = -Q(2 * q, N)
        x = y = -tau / 2
        s = length + tau / 2
        assert 2 * h * (3 - N) < h - 3 * length - 2 * q
        assert 2 * h * 3 > h - 3 * length
        assert h - 3 * length + 3 * tau == h + tau / 2 - 3 * s - 8 * x
    half = h + tau / 2
    z = half - 3 * s - (13 * x + 3 * y) / 2
    assert min(x, y, z) > 0 and s >= 0
    scale = 2 * tau.denominator * x.denominator
    prices = {10: y, 38: x, 40: z, -10: 0, -38: s, -40: 0}
    assert all((v * scale).denominator == 1 for v in prices.values())
    cost = {k: int(v * scale) for k, v in prices.items()}
    v = cost[-38] + n * cost[38]
    boundary(trials, p, q, cost, [v, v, v + cost[10]], scale, True)
    return z / half


def local_ratio(trials, n, p, q):
    """Sharp D on O using the first raw mark instead of the controller's cut."""
    row = trials[0]
    for i in (0, 1):
        a = row.steps[2 + 6 * i]
        assert a[-2:] == (-40, -10)
        assert Counter(a[:-1]) == Counter({-10: 1, -38: 1, -40: 1, 38: 3, 10: 1})
    c = row.steps[4]
    assert Counter(c) == Counter({-10: 1, -38: 1, -40: 1, 38: 2, 40: 1})
    assert Counter(c[c.index(40) + 1:]) == Counter({-10: 1, -38: 1, -40: 1, 38: n})
    h = 3 * (p + q)
    k = Q(6, n + 4)
    assert 1 <= k <= Q(6, 5)
    assert (Q(3, 2) - k) * h > k * p
    scale = n + 4
    x = 2 * p
    cost = {-10: 0, -38: 0, -40: 0, 38: x, 10: x, 40: scale * h - 8 * x}
    boundary(trials, p, q, cost, [n * x, 2 * x, (n + 1) * x], scale, False)
    return 1 - 2 * k * p / h


def short_test():
    """Only the first nine launches enter the two local detector comparisons."""
    for n, (key, opening, first, *_) in enumerate(SOURCE["A"]["read"](), 1):
        grants, words, raw = first
        assert grants == [21, 40, 38, 40, 10, 0] and key[0] == (n == 2)
        SOURCE["replay"](key[0], opening, [40, 40, 0], words, raw)
        row, _ = SOURCE["measured"](words, key[0])
        assert len(row.steps) == 12
        assert raw[1][:9] == [120] * 3 + [123] * 3 + [126] * 3
        assert row.returns[:3] == (1, 4, 7)
        assert row.steps[2] == row.steps[6] == row.steps[8]
        assert row.steps[2][-2:] == (-40, -10)
        assert Counter(row.steps[2][:-1]) == Counter({-10: 1, -38: 1, -40: 1, 38: 3, 10: 1})
        for i in (1, 4, 7):
            step = row.steps[i]
            assert step.count(40) == 1 and step[-1] == -40
            if i != 7:
                assert Counter(step[step.index(40) + 1:]) == Counter({-10: 1, -38: 1, -40: 1, 38: n})
        a = Counter({-10: 3, -38: 3, -40: 3, 38: 7, 10: 1, 40: 1})
        assert Counter(sum(row.steps[2:5], ())) == a
        assert Counter(sum(row.steps[5:8], ())) == a + Counter({10: 1}) - Counter({38: 1})
        c = Counter({-10: 1, -38: 1, -40: 1, 38: 2, 40: 1})
        assert Counter(row.steps[4]) == c
        assert Counter(row.steps[5]) == c + Counter([10]) - Counter([40])


def check():
    short_test()
    floors = []
    for n, trials in enumerate(SOURCE["check"](), 1):
        evidence(trials, n)
        for p, q in PRICES:
            floors.append((limits(trials, n, p, q), control(trials, n, p, q),
                           local_ratio(trials, n, p, q)))
    return floors


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print("Bounds on reply fractions and the raw ratio", *check())
