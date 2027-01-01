"""Compare turns paid and last exits at the same entrances on A's book."""

from collections import Counter
from fractions import Fraction as F
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
P = run_path(str(HERE.parents[4] / "openRSI/switch/control_path/partitions/read.py"))
CP, E = P["CP"], P["E"]
R = CP["R"]


def follow(state, doors):
    """A single A entrance without the five extra grants."""
    hand = list(state)
    paid = Counter()
    u = 0
    while 0 <= u < 4:
        hand[u] = (hand[u] + 1) % 3
        paid[u, hand[u]] += 1
        u = doors[u][hand[u]]
    return tuple(hand), paid


def turn_counts(paid, w):
    result = []
    for i in (2 - w, 1, w, 3):
        t = paid[i, 0]
        assert paid[i, 1] == paid[i, 2] == t
        result.append(t)
    return result


def decode(b, d):
    """Only two observer receipt counts. All other readings are withheld."""
    diff = b - 2 * d
    w = 2 if diff > 0 else 0
    s, remainder = divmod(diff, 18 if w == 2 else -21)
    if remainder or s <= 0:
        return None
    h = d - (3 if w == 2 else 24) * s
    if h < 0:
        return None
    a = 63 * s + 2 * h if w == 2 else 72 * s + 3 * h
    c = 9 * s + 2 * h if w == 2 else 9 * s + h
    return w, s, h, 55 * s + h, a, c


def clock_test(receipts, entrances, w, s):
    a, b, c, d = receipts
    answer = decode(b, d)
    h = entrances - 55 * s
    assert answer == (w, s, h, entrances, a, c)
    assert decode(b + 1, d) != answer
    if h:
        assert decode(b + h, d + 2 * h) != answer


def by_doors(turns, w, doors, entrances, s):
    """Count each issue once at its recipient. A also hears from P."""
    receipts = [entrances, 0, 0, 0]
    for i, t in zip((2 - w, 1, w, 3), turns, strict=True):
        for j in doors[i]:
            if j in range(4):
                receipts[j] += t
    clock_test(receipts, entrances, w, s)
    return receipts


def contrast(t):
    u, b, w, d = t
    return 3 * d + w + 2 * u - 6 * b


def advance_clock(logs, schedule, tag, readings, s):
    """Supply only the matched window ends to the detector, no command flags."""
    prev = (0,) * 7
    boundaries = []
    for _, end in schedule:
        if tag in logs[3][prev[3] : end[3]]:
            boundaries.append(prev)
        prev = end
    bounds = boundaries[81:] + [prev]
    decisions = []
    misses = 0
    for start, end in zip(bounds, bounds[1:]):
        b = logs[4][start[4] : end[4]]
        d = logs[6][start[6] : end[6]]
        rb = sum(j >= 3 for j in b)
        rd = sum(j >= 3 for j in d)
        net = len(d) - 2 * rd
        assert net in (0, 2)
        assert (len(d) - rd >= 2) == (net == 2)
        if net == 2:
            assert (rb, rd) == (2, 1)
        elif (rb, rd) == (2, 1):
            misses += 1
        decisions.append(net == 0)
    advances = []
    for before, after, accept in zip(
        readings, readings[1:] + readings[:1], decisions, strict=True
    ):
        assert (before != after) == accept
        if accept:
            advances.append(before)
    assert len(advances) == 55 * s
    assert Counter(advances) == Counter({k: s for k in set(readings)})
    assert misses % s == 0
    return misses // s


def from_logs(row, logs, schedule, w, s, readings):
    """Exclude only priming at the start. Include all supplementary grants."""
    tag = 3 + row["inlets"][3].index(row["sites"][2])
    missed = advance_clock(logs, schedule, tag, readings, s)
    a = logs[3]
    arrival = [i for i, x in enumerate(a) if x == tag][80]
    cut = next(sizes for _, sizes in schedule if sizes[3] > arrival)
    assert a[: cut[3]].count(tag) == 81
    paid = Counter((i, j) for i in range(4) for j in logs[3 + i][cut[3 + i] :] if j < 3)
    totals = [sum(j >= 3 for j in logs[i][cut[i] :]) for i in range(3, 7)]
    clock_test(totals, a[cut[3] :].count(tag), w, s)
    return turn_counts(paid, w), totals, missed


def ratio(turns, w):
    x, y, z = turns[:3] if w == 2 else turns[2::-1]
    return F(x - y, y - z)


def compare(row, w, doors, tour, setting, unit, observed):
    weights = P["DRIVES"][setting]
    # A near-reference setting uses a single ordinary circuit, with repeats.
    sweeps = CP["SWEEPS"].get(setting, 1)
    visits = Counter()
    for s in tour:
        visits[s] = weights[P["flags"](s, doors, w)]
    extra = visits.total() - 55 * sweeps
    turns = [sweeps * t + extra for t in unit]
    totals = by_doors(turns, w, doors, visits.total(), sweeps)
    if setting in CP["SWEEPS"]:
        readings, schedule, logs = CP["trial"](row, w, doors, tour, setting)
        assert visits == Counter(readings)
        actual, actual_receipts, misses = from_logs(
            row, logs, schedule, w, sweeps, readings
        )
        assert (turns, totals) == (actual, actual_receipts)
        observed.setdefault(w, Counter())[misses] += 1
        # Same census, only one ordinary circuit, all other visits are repeats.
        assert min(visits.values()) >= 1
        alternative = [t + visits.total() - 55 for t in unit]
        assert by_doors(alternative, w, doors, visits.total(), 1) != totals
    paid = ratio(turns, w)
    assert paid == (F(13, 5) if w == 2 else F(5, 2))
    damaged = turns.copy()
    damaged[1] += 1
    assert ratio(damaged, w) != paid

    counts = Counter()
    for s, n in visits.items():
        for event in R["chains"](s, doors, w)[1]:
            counts[event] += n
    p = E["probabilities"](counts)
    a, c = E["geometry"](p)
    f, r = R["paths"](p)
    (k,) = set(y / x for x, y in zip(f, r, strict=True))
    R["chart"](p, a, c, k)
    m = R["matrix"](p, k)
    assert p["volume"] == F(3, 55) and p["uw"] == F(9, 55)
    d = R["volume"](m)
    assert k == (61 - 15 * a) / (6 * a - 2)
    assert d == (a + 1 + 2 * k) / (55 * k) and p["chain"] == k * d
    assert d - F(6, 55) == (a - 3) * (6 * a + 82) / (55 * (61 - 15 * a))
    x = c if w == 2 else a
    path = ratio([r[2 - w] for r in m], w)
    assert path == (2 * x - 1) / (x - 1)
    ref = setting == "base"
    assert (path == paid) == (d == F(6, 55)) == (k == 1) == ref
    # On a cleared repeat the entrance and the five grants pay one turn each.
    response = tuple(R["dot"](r, [2, 1, 1, 2]) for r in m)
    assert (response == (1, 1, 1, 1)) == ref
    assert contrast(turns) == 0
    inputs = [extra * n for n in (2, 1, 1, 2)]
    inputs[2 - w] += 55 * sweeps
    predicted = [R["dot"](r, inputs) for r in m]
    assert contrast(predicted) == 2 * extra * (1 / k - 1)
    assert (contrast(predicted) == 0) == ref
    assert (predicted == turns) == ref
    restored = [F(R["dot"](r, inputs), 55) for r in R["UNIT"]]
    assert restored == turns
    data = (path, a, c, k, d, p["chain"], turns, totals, contrast(predicted))
    assert observed.setdefault((setting, w), data) == data


def check():
    raw = decompress((HERE.parent / "books.json.gz").read_bytes())
    assert (
        sha256(raw).hexdigest()
        == "264a80bc1e7e97ea3a82ae38d42497f719d4813bf87177f1c2fc5c1645bc4028"
    )
    observed = {}
    cases = Counter()
    for row in json.loads(raw):
        if row["funds"] != 5400:
            continue
        w, doors, words, n, over = E["R"]["replay"](row)
        assert over == 0
        P["feeder"](row)
        tour = E["R"]["trips"](doors, words, n)[81:136]
        assert len(set(tour)) == 55
        ordinary = Counter()
        for s, t in zip(tour, tour[1:] + tour[:1], strict=True):
            actual, paid = follow(s, doors)
            assert actual == t
            assert sum(n for (i, _), n in paid.items() if i == 3) <= 1
            ordinary.update(paid)
            # The checked repeat pays every door once and restores this state.
            assert P["advance"](s, doors, row["sites"][3:], True) == s
        unit = turn_counts(ordinary, w)
        assert unit == ([21, 8, 3, 1] if w == 2 else [3, 9, 24, 8])
        ctrl, schedule, logs = CP["trial"](row, w, doors, tour, "control")
        assert len(ctrl) == 846
        ctrl_turns, ctrl_totals, misses = from_logs(row, logs, schedule, w, 9, ctrl)
        observed.setdefault(w, Counter())[misses] += 1
        assert by_doors(ctrl_turns, w, doors, len(ctrl), 9) == ctrl_totals
        for setting in P["DRIVES"]:
            compare(row, w, doors, tour, setting, unit, observed)
            cases[setting, w] += 1
    assert cases == Counter({(s, w): 6 for s in P["DRIVES"] for w in (0, 2)})
    assert observed[2] == {0: 24} and observed[0] == {1: 16, 3: 8}
    print("Mistaken repeats on A=U, A=W", observed[2], observed[0])
    for s in P["DRIVES"]:
        left, *data, tu, ru, ju = observed[s, 2]
        right, *other, tw, rw, jw = observed[s, 0]
        assert data == other and ju == jw
        print(s, left, right, *data, ru, rw, ju)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
