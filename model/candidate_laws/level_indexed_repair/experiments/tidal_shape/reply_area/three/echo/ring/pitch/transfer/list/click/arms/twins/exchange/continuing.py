"""Predict a pair of continuing signed currents from four early increments."""

from collections import Counter
from fractions import Fraction as F
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
LAST = run_path(str(HERE / "last_issue.py"))
G = LAST["G"]
S, U = G["S"], G["U"]
assert U == (19, 8, 21, 38, 23, 10, 3, 40)


def capture(priority, shift, books):
    """Prefix lengths in the signed past, immediately before each relay issues."""
    paid = G["P"]["G"]["ROUTES"](priority, books)
    past = [[0] * 8 for _ in U]
    sums = [[0] for _ in U]
    sent = {}
    pos, used = [0] * 8, [0] * 8
    cuts = {1: {}, 4: {}}
    tickets = Counter()
    while True:
        old = sum(pos)
        for i, w in enumerate(books):
            while pos[i] < len(w):
                j = pos[i]
                code = w[j]
                if code >= 3:
                    here, sender, there = paid[i][used[i]]
                    assert here == j
                    if (sender, there) not in sent:
                        break
                    past[i] = list(map(max, past[i], sent[sender, there]))
                    if i in cuts and sender in (0, 7):
                        tickets[i] += 1
                    used[i] += 1
                elif i in cuts and j and w[j - 1] >= 3:
                    # Each intake here has exactly one sponsor payment.
                    assert tickets[i] == len(cuts[i]) + 1
                    k = tickets[i] - 4 * shift
                    total = sum(sums[h][idx] for h, idx in enumerate(past[i]))
                    cuts[i][k] = (total, j, tuple(past[i]))
                past[i][i] = j + 1
                delta = 0
                if code < 3:
                    sent[i, j] = tuple(past[i])
                    if 1 <= i <= 6:
                        v = S["P"]["NEAR"][i][code]
                        delta = int(v == U[1 + i % 6]) - int(v == U[1 + (i - 2) % 6])
                sums[i].append(sums[i][-1] + delta)
                pos[i] += 1
        if old == sum(pos):
            break
    assert pos == list(map(len, books))
    return cuts


def window(cuts, start, size):
    return tuple(
        tuple(z[k + 1][0] - z[k][0] for k in range(start, start + size))
        for z in (cuts[1], cuts[4])
    )


def moments(pair):
    x, y = pair

    def mean(u, v):
        return F(sum(i * j for i, j in zip(u, v, strict=True)), len(u))

    return mean(x, x), mean(y, y), mean(x, y)


# Four-entry words start at 49 and 85, respectively, plus 4s.
H = F(1, 2)
PRE = {
    (2, H): ((2, 0, 0, -2), (0, 1, 0, -1)),
    (0, 1): ((0, 0, 0, 0), (1, -1, -1, 1)),
    (0, H): ((0, 0, 0, 0), (0, 1, 0, -1)),
    (H, 0): ((0, -1, 0, 1), (0, 0, 0, 0)),
}
AFTER = {
    (2, H): ((0, 0, -2, 2), (0, 0, 1, -1)),
    (0, 1): ((0, 0, 1, -1), (1, -1, -1, 1)),
    (0, H): ((0, 0, 0, 0), (2, -2, 1, -1)),
    (H, 0): ((0, 0, 3, -3), (1, 1, -1, -1)),
}
POST = {
    (2, H): (2, H, -1),
    (0, 1): (H, 1, -H),
    (0, H): (0, 5 * H, 0),
    (H, 0): (9 * H, 1, 0),
}


def transfer(word):
    """Sharp relative covariance error at lags 1 to 4 on sixteen origins."""
    assert len(word) == 20 and word[:16] == word[4:] and sum(word) == 0
    c = [F(sum(word[j] * word[j + i] for j in range(16)), 16) for i in range(5)]
    assert c[0] == c[4] and c[1] == c[3] and sum(c[:4]) == 0
    if not c[0]:
        return None
    m = min(c[1:4])
    assert 3 * m <= -c[0]
    err = (c[0] - m) / 2
    p = (c[0] + m) / (2 * c[0])
    assert 0 <= p <= 1 and max(abs(v - p * c[0]) for v in c[1:]) == err
    return err / c[0]


def check(panel):
    limits, ratios = Counter(), Counter()
    for priority, shift, route, command, n, log, raw, *_ in panel:
        books = tuple(map(bytes.fromhex, raw))
        cuts = capture(priority, shift, books)
        key = moments(window(cuts, 49, 4))[:2]
        predicted = POST[key] if n else moments(PRE[key])
        words = (AFTER if n else PRE)[key]
        late = window(cuts, 85, 20)
        assert moments(late) == predicted
        assert late == tuple(ch * 5 for ch in words)
        gap = S["sample"](books[5], 10, 54 + 3 * shift, check_rates=True)
        assert gap == (1 if key[0] else 3)
        assert key == (((2, H), (0, 1)), ((0, H), (H, 0)))[route][command]
        for word in window(cuts, 49, 20) + late:
            e = transfer(word)
            if e is not None:
                ratios[e] += 1

        if n:
            # First issue after 8's extra purchase. Indices are zero-based,
            # prefix lengths include all entries strictly before the cut.
            t, cost = [(j, g) for v, j, g in log if v == 8][-1]
            assert cost == 1 and moments(PRE[key]) != predicted
            start = S["receipt"](books[1], n + 6 * shift)
            assert start <= t and all(c >= 3 for c in books[1][start:t])
            at = next(k for k, val in cuts[1].items() if val[1] == t)
            assert 67 < at < 81
            assert cuts[1][at][2][4] > cuts[4][67][1]
            assert cuts[4][81][2][1] > t
            if cuts[1][at][2][4] <= cuts[4][68][1]:
                limits["order"] += 1

        # Retrospective extent, including the first misses at both boundaries.
        def matches(k, pair):
            return window(cuts, k, 1) == tuple((w[(k - 49) % 4],) for w in pair)

        end = min(map(max, cuts.values())) - 1
        assert end == 198 - 4 * shift
        assert all(matches(k, PRE[key]) for k in range(46, 71))
        assert all(matches(k, words) for k in range(81, end + 1))
        for k, pair in ((45, PRE[key]), (71, PRE[key]), (80, words)):
            if not matches(k, pair):
                limits[k] += 1
        assert (moments(window(cuts, 45, 24))[:2] != key) == (route == command == 1)
    print(len(panel), "settings. Boundary misses", dict(limits))
    return limits, ratios


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    limits, ratios = Counter(), Counter()
    follow = run_path(str(HERE / "follow_up.py"))
    for source in (G, LAST, follow):
        misses, errors = check(source["records"]())
        limits.update(misses)
        ratios.update(errors)
    assert limits == Counter({45: 134, 71: 16, 80: 58, "order": 48})
    assert ratios == Counter({F(1): 824, F(3, 4): 640, F(19, 20): 124})
    print("Relative errors", {str(k): n for k, n in ratios.items()})
