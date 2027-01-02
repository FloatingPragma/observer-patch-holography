"""A one-grant balance meter. Decode before consulting the admission record."""

from collections import Counter
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
PARITY = run_path(str(HERE / "parity_work.py"))
T, E = PARITY["T"], PARITY["E"]
ENDS = tuple(j for k in PARITY["BALANCES"] for j in (k - 3, k))
ORDERS = (6, 13, 20, 26, 31, 33, 39, 46)
IDS = T["P"]["IDS"]
RAW = "1abbaf6f94c1af393b890743f82ed433cceab489f58a575b4a01745a269a1366"
FIRST = "dbf0cc30cb24b6cc299ca1f73e9c66c7bc3a2dc26df44125cbe7c85ff145f304"
ALL = "5ec855d044978eddceeba5d37d3f2db3ed3028e5ad4733cd081a78bc3862fbf2"


def histories():
    panel = T["load"](T["EX"] / "two_readings.json.gz", T["PANEL"])
    drives = T["load"](E["SKY"] / "drives.json.gz", T["DRIVES"])
    saved, books = {}, Counter()
    for row, q in zip(panel, drives, strict=True):
        if row[2] != row[3]:
            continue
        key = tuple(row[:6])
        w = T["decode"](row, q[3])
        books[tuple(w[u] for u in IDS)] += 1
        saved[key] = q
    assert sorted(books.values()) == [72, 72]
    return saved


def capacities(w):
    seq = w[10]
    limits = {j: a - 1 for j, (a, v) in enumerate(E["read"](seq), 1) if v == -42}
    assert len(limits) == 48 and sum(c + 1 for c in limits.values()) == 2385
    assert list(limits)[-2:] == [179, 185] and limits[179] == limits[185] == 0
    assert tuple(limits[j] for j in ENDS) == (
        91,
        88,
        76,
        73,
        61,
        58,
        48,
        45,
        37,
        34,
        33,
        30,
        20,
        17,
        5,
        2,
    )
    before = 0
    for n, (j, cap) in enumerate(limits.items(), 1):
        if n <= 47:
            assert seq[j - 3 : j] == (-3, -23, -42)
            assert all(v > 0 for v in seq[before : j - 3])
            assert j - before <= 5 and cap >= 47 - n
        before = j
    # Count the possible nonincreasing vectors of numbers still to admit.
    ways = [1]
    for cap in reversed(limits.values()):
        ways = [sum(ways[: d + 1]) for d in range(cap + 1)]
    assert sum(ways) == 13534290139718722289551174677900861007
    # Both recipient books have the same matched ordinals at the eight pairs.
    for k, r in zip(PARITY["BALANCES"], ORDERS, strict=True):
        for u in (3, 23):
            for j, a in [(k - 3, r - 1), (k, r)]:
                assert seq[:j].count(-u) == a <= w[u].count(10)
    assert sum(r % 2 for r in ORDERS) == 4
    return limits


def unchanged(saved):
    cases = T["load"](HERE / "parity_grants.json.gz", RAW)
    assert len(cases) == 2
    for pr, (key, programs) in enumerate(cases):
        assert key == [bool(pr), 0, 0, 0, 113, 118]
        ref = saved[tuple(key)]
        w = T["decode"](key, ref[3])
        cap = capacities(w)
        masks = set()
        for tag, grants, words, echo in programs:
            assert sum(n for j, n in grants) == 103 and echo == ref[7]
            if tag == "late":
                assert grants == [[0, 100], [178, 3]]
                alt = T["decode"](key, words)
                assert alt[10][:174] == w[10][:174] and alt[10][174] != w[10][174]
                continue
            assert words == ref[3]
            if tag == "immediate":
                assert grants == [[0, 103]]
                continue
            if tag == "two":
                assert grants == [[0, 101], [175, 2]]
                continue
            assert grants[0] == [0, 87]
            mask = int(tag)
            masks.add(mask)
            diff, odd = [], []
            for i, j in enumerate(ENDS):
                d = 103 - sum(n for cut, n in grants if cut < j)
                assert 0 <= d <= cap[j] and d == (mask >> i).bit_count()
                diff.append(d % 2)
                odd.append((1 + cap[j] - d) % 2)
            observed = sum(
                (x ^ y) << i
                for i, (x, y) in enumerate(zip(diff, diff[1:] + [0], strict=True))
            )
            assert observed == mask
            if mask == 21845:
                assert odd[::2] == odd[1::2]
        assert len(programs) == 23
        assert masks == {0, *(1 << j for j in range(16)), 65535, 21845, 43690}
    print("22 matching schedules and one late control per priority")


def balance(three, twenty_three, probe_three):
    """Only the two relay books after the cut enter this calculation."""
    a, b = three.count(10), twenty_three.count(10)
    returns = three.count(-10) + twenty_three.count(-10)
    if a == b + 1:
        paid = 3 * b + 1
    else:
        assert a == b
        paid = 3 * b if 10 in probe_three else 3 * b - 1
    return 1 + paid - returns


def check_trials(saved):
    small = T["load"](HERE / "balance_replies.json.gz", FIRST)
    large = T["load"](HERE / "all_balances.json.gz", ALL)
    assert len(small) == len(large) == 2
    for pr, ((key, trials), (prefix_key, prefix_trials)) in enumerate(
        zip(large, small, strict=True)
    ):
        assert key == prefix_key == [bool(pr), 0, 0, 0, 113, 118]
        w = T["decode"](key, saved[tuple(key)][3])
        cap = capacities(w)
        cuts, witness, seen, replies = {}, {}, {}, {}
        types, seven = Counter(), Counter()
        local = {u: set() for u in [3, 23]}
        for d, j, p, x, y in trials:
            receipt, probe = T["decode"](key, x), T["decode"](key, y)
            answer = balance(receipt[3], receipt[23], probe[3])
            # Compare with admissions and signed prefix only after decoding.
            assert answer == 1 + cap[j] - d
            assert p[IDS.index(10)] == j and p == cuts.setdefault(j, p)
            assert (d, j) not in replies
            replies[d, j] = [p, x, y]
            a, b = receipt[3].count(10), receipt[23].count(10)
            types[a - b, probe[3].count(10)] += 1
            n = sum(v < 0 for v in receipt[10])
            assert receipt[10].count(-3) == a and receipt[10].count(-23) == b
            assert answer == 1 + n - sum(v > 0 for v in receipt[10])
            for u in local:
                local[u].add((j, receipt[u], probe[u]))
            # Every other worker may share its ordered book, even before the probe.
            other = (j, tuple(receipt[u] for u in IDS if u != 10))
            seven[other] += 1
            if j == 18 and d in (5, 6):
                assert a == b == 40
                assert receipt[3].count(-10) + receipt[23].count(-10) == 34
                witness[d] = (other, answer, 10 in probe[3])
            # Check the relays' counts and one bit suffice for the balance.
            pair = (
                j,
                a,
                b,
                receipt[3].count(-10) + receipt[23].count(-10),
                10 in probe[3],
            )
            assert answer == seen.setdefault(pair, answer)
        assert set(replies) == {(d, j) for j in cap for d in range(cap[j] + 1)}
        assert len(replies) == 2385
        assert len(prefix_trials) == 247
        assert {(d, j) for d, j, *_ in prefix_trials} == {
            (d, j) for j in ENDS for d in range(min(cap[j], 16) + 1)
        }
        for d, j, *response in prefix_trials:
            assert response == replies[d, j]
        assert types == {(0, 1): 1136, (0, 0): 602, (1, 0): 647}
        assert Counter(seven.values()) == {1: 1709, 2: 338}
        assert witness[5][0] == witness[6][0]
        assert witness[5][1:] == (87, True) and witness[6][1:] == (86, False)
        assert (len(local[3]), len(local[23])) == (2181, 2210)
        print(
            "Priority",
            pr,
            "recovered",
            len(replies),
            "repeated",
            len(prefix_trials),
            "cases",
            types,
        )


def stop_control(saved):
    digest = "204cde2e6dfc5aaa9cab62b4019ed04706d76ebe2260151dae05d90746d86306"
    cases = T["load"](HERE / "stop_72.json.gz", digest)
    assert len(cases) == 2
    for pr, (key, trials) in enumerate(cases):
        assert key == [bool(pr), 0, 0, 0, 113, 118]
        ref = saved[tuple(key)]
        cap = capacities(T["decode"](key, ref[3]))
        vectors = []
        for tag, grants, words, echo, visits in trials:
            assert words == ref[3] and echo == ref[7]
            if tag == "separate":
                assert grants == [[0, 40], [68, 3], [72, 2], [75, 58]]
                assert visits == [[70, 72], [73, 75]]
            else:
                assert tag == "inside"
                assert grants == [[0, 40], [70, 3], [73, 2], [75, 58]]
                assert visits == [[70, 70], [71, 73], [74, 75]]
            vector = {
                j: 1 + m - sum(n for k, n in grants if k >= j) for j, m in cap.items()
            }
            assert vector[72] == 2
            vectors.append(vector)
        assert [t[0] for t in trials] == ["separate", "inside"]
        assert vectors[0] == vectors[1]


def window_test(saved):
    groups = [
        [96, 94, 92, 89, 88],
        [81, 79, 77, 74, 73],
        [66, 64, 62, 59, 57],
        [49, 46, 45],
        [38, 35, 34, 31, 29],
        [23, 21, 18, 16, 14],
        [6, 3, 1],
    ]
    for pr in (False, True):
        key = (pr, 0, 0, 0, 113, 118)
        w = T["decode"](key, saved[key][3])
        cap = capacities(w)
        last = 0
        for i, answers in zip(range(1, 22, 3), groups, strict=True):
            lo, hi = E["window"](w, (40, 23, 10), i, i + 3)
            assert last < lo < hi
            last = hi
            actual = [1 + v for j, v in cap.items() if lo < j < hi]
            assert actual == answers and len(set(answers)) == len(answers)
    F = PARITY["S"]["F"]
    low, high = F["LOW"], F["HIGH"]
    assert low * 16 / 5 > (16 + 4 * high) / 3
    action = (80 + 28 * low) / 3
    assert 56 * F["optical"](0) * action * 100 > 869**2
    assert 882 * action > 49381
    print("Seven windows with 31 stopped balances, release above 49381")


def check():
    saved = histories()
    stop_control(saved)
    window_test(saved)
    unchanged(saved)
    check_trials(saved)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
