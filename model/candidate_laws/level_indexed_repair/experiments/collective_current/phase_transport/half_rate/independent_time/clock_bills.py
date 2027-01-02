"""Price the free half-rate releases on matched copies of the seven buyers."""

from collections import Counter
from itertools import combinations, groupby
from dataclasses import replace
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
P = run_path(str(HERE / "passive.py"))
BUY = HERE.parents[1] / "orbit_work"
CHECK = run_path(str(BUY / "read.py"))
FILE = HERE / "clock_bills.json.gz"
DIGEST = "5a1b6de3faa6820edc96759ea2f182ae19a409fbb3c91ca5ca06229f7d381b49"
FOLLOW = HERE / "clock_follow.json.gz"
CHECKSUM = "5da55979df658bf5a4d4e6e865230e690f5516f059c7dbfe1abb593b0f9ca8cd"
REST = HERE / "clock_remaining.json.gz"
REST_HASH = "6acf29b529c4d2c9c91e68a2d29072cb567ec7cf12d52e198caa959c94a84d22"
WORD = {0: "10", 5: "10", 1: "1100", 12: "1100", 54: "0011", 71: "0011", 84: "0011"}


def acquire(raw, follow=False):
    exp = run_path(str(HERE / "passive_run.py"))
    basket = run_path(str(BUY / "acquire.py"))["basket"]
    starts = exp["openings"]()
    for level, reverse in ([(5, False)] if follow else []) + [
        (202, False),
        (202, True),
    ]:
        targets = (1, 2, 9, 10, 12) if follow else tuple(range(3, 9))
        if level == 5:
            targets = (3, 4, 5, 6, 8)
        if follow == 2:
            if level != 202 or reverse:
                continue
            targets = (3, 4, 5, 6)
        _, at = P["layout"](level, False)
        caller, primary, secondary = (at[v] for v in (2034, 2045, 1941))
        base, nodes, orbit, shifts, sources = exp["prepare"](level, reverse)
        order = [nodes[v] for v in orbit]
        assert orbit[0] == caller
        for flip in (False, True):
            if follow == 2 and flip:
                continue
            panel = list(P["trials"](raw[f"{level}/{int(reverse)}/{int(flip)}"]))
            for case in sorted(set(range(96)) - WORD.keys()) if follow == 2 else WORD:
                amounts, doors = starts[case]
                local = [(k + j) % 3 for k, j in zip(doors, shifts, strict=True)]
                start = exp["FULL"]["launch"](base, nodes, orbit, amounts, local)
                mask = start.a.mask.copy()
                mask.fill(0)
                mask[sources] = (1, 2, 4, 8)
                priority = start.a.priority.copy()
                if flip:
                    priority = priority[:, ::-1].copy()
                bank = type(start)(
                    replace(start.a, sources=sources, mask=mask, priority=priority)
                )
                i = nodes[caller]
                keys = {
                    3 + list(priority[i]).index(nodes[u]): u
                    for u in (primary, secondary)
                }
                cuts, count = [], Counter()
                while len(cuts) < 2 * len(targets):
                    assert not bank.settled
                    before = len(bank.words(i))
                    bank.advance(limit=1, reverse=reverse)
                    arrivals = [
                        keys[q % 8] for q in bank.words(i)[before:] if q % 8 in keys
                    ]
                    if not arrivals:
                        continue
                    assert len(arrivals) == 1, (level, case, arrivals, count)
                    (payer,) = arrivals
                    count[payer] += 1
                    if count[payer] not in targets:
                        continue
                    prefix = [len(bank.words(h)) for h in order]
                    repeats = []
                    bill = basket(bank, order, nodes, False, repeats)
                    plus = basket(bank, order, nodes, True, None)
                    cuts.append([prefix, bill, repeats[0], plus])
                bank.advance(reverse=reverse)
                assert bank.settled
                assert panel[case] == {
                    u: bank.words(k).tobytes() for u, k in nodes.items()
                }
                yield (
                    [level, reverse, flip, case, cuts]
                    if follow
                    else [reverse, flip, case, cuts]
                )


def encode(raw, follow=False):
    return json.dumps(
        list(acquire(raw, follow)), separators=(",", ":"), sort_keys=True
    ).encode()


def price(r, archives, follow):
    level, reverse, flip, case, cuts = r if follow else [202, *r]
    data = archives[level, reverse, flip][case]
    chart, at = P["layout"](level, flip)
    names = [at[u] for u in (2034, 2039, 2036, 1995, 1998, 1993, 2032)]
    assert names == list(P["LAB"]["LAYOUT"](level)[2][1][:7])
    caller, p, s = (at[u] for u in (2034, 2045, 1941))
    roster = {str(u): chart[u] for u in chart}
    pairs = (1, 2, 9, 10, 12) if follow else tuple(range(3, 9))
    if level == 5:
        pairs = (3, 4, 5, 6, 8)
    if follow == 2:
        pairs = (3, 4, 5, 6)
    words = data[caller].translate(P["STRIP"])
    values = {}
    for k, (prefix, jobs, again, bonus) in enumerate(cuts):
        payer, n = (p, s)[k % 2], pairs[k // 2]
        pos = prefix[0]
        prior = words[:pos]
        start = max(i for i, code in enumerate(prior) if code < 3) + 1
        slot = chart[caller][1].index(payer) + 3
        assert prior.count(slot) == n and slot in prior[start:]
        assert words[pos - 1] >= 3 and words[pos] < 3
        assert len(prefix) == len(names)
        prices, end = CHECK["purchase"](jobs, names, roster)
        repeat, fixed = CHECK["purchase"](again, names, roster, end)
        cheap, final = CHECK["purchase"](bonus, names, roster)
        assert fixed == end == final == (5, 9, 5, 5, 5, 5, 1)
        assert sum(repeat) == 28
        assert jobs["books"] == bonus["books"]
        assert cheap == (prices[0] - 1, *prices[1:])
        # Compare the first outgoing door against the cut in each enrolled book.
        for u, stop in zip(names, prefix, strict=True):
            issued = [q % 8 for q in data[u][:stop] if q % 8 < 3]
            after = [q % 8 for q in bytes.fromhex(jobs["books"][str(u)]) if q % 8 < 3]
            if issued:
                assert after[0] == (issued[-1] + 1) % 3
        assert prices[0] == 12 - (pos - start)
        values[2 * (n - 3) + k % 2] = prices
    assert len(values) == 2 * len(pairs)
    return (level, reverse, flip, case), values


def add(a, b, sign=1):
    return tuple(x + sign * y for x, y in zip(a, b, strict=True))


def norm(a):
    return sum(x * x for x in a)


def read():
    raw = P["load"]()
    archives = {}
    bills = {}
    for follow, (path, digest) in enumerate(
        ((FILE, DIGEST), (FOLLOW, CHECKSUM), (REST, REST_HASH))
    ):
        data = decompress(path.read_bytes())
        assert sha256(data).hexdigest() == digest
        if "--native" in sys.argv:
            assert encode(raw, follow) == data
        for level, rev in ((202, False), (202, True), (5, False)):
            for flip in (False, True):
                key = level, rev, flip
                if key not in archives:
                    panel = f"{level}/{int(rev)}/{int(flip)}"
                    archives[key] = list(P["trials"](raw[panel]))
        for row in json.loads(data):
            key, values = price(row, archives, follow)
            panel = bills.setdefault(key, {})
            assert not values.keys() & panel.keys()
            panel.update(values)
    return bills


def dictionary():
    """All allowed continuations under the exterior pattern, with origin hidden."""
    lab = P["LAB"]
    inv = lab["INV"]
    _, _, rings, chart, _ = lab["LAYOUT"](5)
    ports, stream = lab["passive"](chart, rings[1], lab["load"]("aliases")[0][2], 20)
    assert stream[:4] * 5 == stream
    classes = inv["spectrum"](ports, stream[:10])
    cycles = Counter()
    for group in classes.values():
        for state in group:
            initial = state
            cycle = []
            for j in range(8):
                if j % 2 == 0:
                    assert sum(state[0]) == 6 and state[0][1::2] == (0, 0, 0)
                    cycle.append(tuple(3 - 2 * n for n in state[0][::2]))
                state, out = inv["step"](ports, state, stream[j][0])
                assert out == stream[j][1]
            assert state == initial
            cycles[tuple(cycle)] += 1
    assert len(cycles) == 7 and sum(cycles.values()) == 42
    words = {cycle[t:] + cycle[:t] for cycle in cycles for t in range(4)}
    assert len(words) == 14
    assert {norm(row[0]) for row in words if row[0] == row[2]} == {4, 12, 20}
    assert len({w[0] for w in words}) == 12
    for a, b in combinations(range(4), 2):
        assert len({tuple((v[a], v[b]) for v in w) for w in words}) < 14
    for subset in combinations(range(4), 3):
        assert (
            len({tuple(tuple(v[i] for i in subset) for v in w[:2]) for w in words})
            == 14
        )
    return {tuple(v[1:] for v in w[:2]): w for w in words}


def predict_hidden(bills, center):
    lookup = dictionary()
    measured = list(P["trials"](P["load"]()["202/0/0"]))
    stats = Counter()
    for i in range(96):
        prices = bills[202, False, False, i]
        key = tuple(
            tuple(2 * prices[t][j] - center[j] for j in (2, 4, 6)) for t in (1, 2)
        )
        word = lookup[key]
        forecast = [word[(t - 1) % 4] for t in range(3, 8)]
        actual = [add(add(prices[t], prices[t]), center, -1)[::2] for t in range(3, 8)]
        live = measured[i][65180]
        chart = P["layout"](202, False)[0]
        codes = {3 + chart[65180][1].index(v): v for v in (65157, 65171)}
        groups = {}
        seen = Counter()
        marker = None
        for issue, ops in groupby(live, lambda op: op % 8 < 3):
            block = list(ops)
            if not issue:
                senders = [codes[q % 8] for q in block if q % 8 in codes]
                if len(groups) == 12:
                    break
                (primary,) = senders
                seen[primary] += 1
                marker = 2 * (seen[primary] - 3) + int(primary == 65171)
            elif marker is not None:
                assert marker not in groups
                groups[marker] = len(block)
                marker = None
        for t, (expect, result) in enumerate(zip(forecast, actual, strict=True), 3):
            held = i not in WORD
            stats[held, "all"] += 1
            stats[held, "prices"] += int(result == expect)
            stats[held, "issues"] += int(2 * groups[t] == 3 - expect[0])
        stats[held, "slow"] += int(word[0] != word[2])
    return stats


def summary():
    bills = read()

    # All vectors in the algebra below are in half-grants.
    def sample(i, t=0):
        return bills[202, False, False, i][t]

    center = add(sample(0), sample(0, 1))
    even = add(add(sample(1), sample(54)), center, -1)
    odd = add(sample(1), sample(54), -1)
    second = add(sample(0), sample(0, 1), -1)
    assert (norm(even), norm(odd), norm(second)) == (8, 4, 4)
    assert norm(add(odd, second)) == 8
    assert even == (0, 0, -2, 0, 2, 0, 0)
    orbit = (odd, second, tuple(-x for x in odd), tuple(-x for x in second))

    def predict(i, t):
        if i in (0, 5):
            return add(center, second if i == 0 else odd, (-1) ** (t % 2))
        common = add(center, even, (-1) ** (t % 2))
        return add(common, orbit[t % 4], 1 if i in (1, 12) else -1)

    stats = Counter()
    misses = Counter()
    for (level, rev, flip, i), prices in bills.items():
        if i not in WORD:
            continue
        for t, actual in prices.items():
            target = predict(i, t)
            count = sum(2 * x != y for x, y in zip(actual, target, strict=True))
            if level == 202 and 0 <= t < 12:
                assert count == 0 and sum(actual) == 50
                key = "first"
            elif level == 5 and t >= 10 or level == 202 and t >= 18:
                key = f"{level} late"
            else:
                key = f"{level} test"
            if count:
                misses[level, i, t] += 1
            stats[key, "all"] += 1
            stats[key, "match"] += int(not count)
            stats[key, "errors"] += count
    assert stats["first", "all"] == stats["first", "match"] == 336
    for name, total, good, errors in (
        ("202 test", 224, 220, 8),
        ("5 test", 112, 98, 14),
        ("202 late", 56, 0, 92),
        ("5 late", 28, 0, 60),
    ):
        assert (stats[name, "all"], stats[name, "match"], stats[name, "errors"]) == (
            total,
            good,
            errors,
        )
    assert misses[202, 5, -4] == 4 and sum(misses[5, i, 7] for i in WORD) == 14
    hidden = predict_hidden(bills, center)
    assert sum(len(v) for v in bills.values()) == 1468
    for is_new, count, slow in ((True, 445, 0), (False, 35, 5)):
        assert (
            hidden[is_new, "all"]
            == hidden[is_new, "prices"]
            == hidden[is_new, "issues"]
            == count
        )
        assert hidden[is_new, "slow"] == slow
    # The same measured vector can have different successors.
    one, two = [bills[202, False, False, i] for i in (1, 2)]
    assert one[1] == two[1] and one[2] != two[2]
    # The phase assignment is checked in the individual signed books.
    word = run_path(str(HERE / "midpoint.py"))["summary"]()
    for (level, rev, flip, i), prices in bills.items():
        if i not in WORD:
            continue
        phase = word[f"{level}/{int(rev)}"][i]
        for t, bill in prices.items():
            assert bill[0] == 11 - int(phase[t + 4])
    print("1,468 matched purchases. Held 220 / 224 and 98 / 112. Late 0 / 84.")
    print(
        "Three buyers predict the fourth on 445 held bills and 35 calibration checks."
    )
    return center, even, orbit, bills, stats


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    summary()
