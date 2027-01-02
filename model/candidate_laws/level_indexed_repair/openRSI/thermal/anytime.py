"""Minimum external interventions compatible with eight complete contact words."""

from fractions import Fraction as Q
from functools import lru_cache
from itertools import product
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
B = run_path(str(HERE / "books.py"))
D, IDS, LINKS = B["D"], B["IDS"], B["LINKS"]
SIDE = (1, 0) * 4
SOURCES = (5, 6)  # indices of 10 and 3, in visiting lane order
assert tuple(IDS[i] for i in SOURCES) == (10, 3)

# (number of committed half-visits before funding, units for 10, units for 3)
# Fixed witnesses for both priorities. Keys are preparation and starting lane.
WITNESS = {
    (0, 0): [
        (0, 0, 1),
        (2, 2, 1),
        (6, 3, 3),
        (13, 1, 1),
        (27, 5, 1),
        (29, 0, 3),
        (35, 0, 1),
        (39, 2, 1),
        (41, 0, 1),
        (46, 1, 1),
        (53, 3, 1),
        (55, 0, 1),
        (61, 0, 1),
        (63, 3, 1),
        (65, 0, 2),
    ],
    (0, 1): [
        (0, 2, 1),
        (2, 0, 1),
        (5, 3, 3),
        (12, 1, 1),
        (26, 5, 1),
        (28, 0, 3),
        (34, 0, 1),
        (38, 2, 1),
        (40, 0, 1),
        (45, 1, 1),
        (52, 3, 1),
        (54, 0, 1),
        (60, 0, 1),
        (62, 3, 1),
        (64, 0, 2),
    ],
    (1, 0): [
        (0, 0, 1),
        (4, 2, 0),
        (11, 1, 2),
        (13, 3, 3),
        (31, 2, 1),
        (37, 2, 2),
        (43, 1, 2),
        (49, 2, 1),
        (57, 1, 2),
        (67, 2, 1),
        (73, 1, 2),
        (75, 3, 3),
    ],
    (1, 1): [
        (0, 2, 1),
        (8, 1, 2),
        (10, 3, 3),
        (28, 2, 1),
        (34, 2, 2),
        (40, 1, 2),
        (46, 2, 1),
        (54, 1, 2),
        (64, 2, 1),
        (70, 1, 2),
        (72, 3, 3),
    ],
}


def replay(h, slots, lane, plan, budget=20):
    # Direct service with explicit hands, balances and settlement stops.
    grants = {t: (a, b) for t, a, b in plan}
    assert len(grants) == len(plan) and 0 in grants
    assert all(a >= 0 and b >= 0 and a + b for a, b in grants.values())
    assert tuple(map(sum, zip(*grants.values()))) == (budget, budget)
    ready = list(h)
    extra = [0] * 8
    logs = [bytearray() for _ in IDS]
    idle, t = 2, 0
    first = False
    marks = []
    while t in grants or idle < 2:
        assert t < 20 * budget
        if t in grants:
            a, b = grants.pop(t)
            first = first or a > 0
            extra[5] += a
            extra[6] += b
            idle = 0
        paid = False
        pending = [[] for _ in IDS]
        for i in range(8):
            if SIDE[i] != lane:
                continue
            for _ in range(min(3, extra[i])):
                paid = True
                door = ready[i]
                logs[i].append(door)
                if i == 5 and first:
                    if door == 1:
                        marks.append(sum(x < 3 for x in logs[i]))
                    first = False
                ready[i] = (door + 1) % 3
                extra[i] -= 1
                j = LINKS[i][door]
                if j != 8:
                    assert SIDE[j] != lane
                    pending[j].append(3 + slots[IDS[j]].index(IDS[i]))
        for j, sent in enumerate(pending):
            extra[j] += len(sent)
            logs[j].extend(sorted(sent))
        t += 1
        lane ^= 1
        idle = 0 if paid else idle + 1
    assert not grants and not any(extra) and tuple(ready) == h
    return tuple(map(bytes, logs)), marks


def local_bound(word):
    # Short runs end with no extra stock left.
    debt = last = need = run = 0
    for x in word + bytes([3]):
        if x < 3:
            debt += 1
            run += 1
        else:
            if 0 < run < 3:
                assert debt >= last
                need += int(debt > last)
                last = debt
            debt -= 1
            run = 0
    return need


def reader(words, h, slots, budget, witness=None):
    """Return minimum grant counts and every realizable hit mask at 10."""
    end = tuple(map(len, words))
    # At each prefix store the debit excess and the next consecutive issues.
    rows = {}
    for i, w in enumerate(words):
        debt = [0]
        for x in w:
            debt.append(debt[-1] + (1 if x < 3 else -1))
        assert debt[-1] == budget * (i in SOURCES)
        issued = [x for x in w if x < 3]
        assert all(x == (h[i] + k) % 3 for k, x in enumerate(issued))
        for p in range(len(w) + 1):
            due = []
            for x in w[p : p + 3]:
                if x >= 3:
                    break
                j = LINKS[i][x]
                due.append(None if j == 8 else (j, 3 + slots[IDS[j]].index(IDS[i])))
            rows[i, p] = debt[p], due

    def step(pos, lane, total):
        after = list(pos)
        incoming = [[] for _ in IDS]
        for i in range(1 - lane, 8, 2):
            debt, due = rows[i, pos[i]]
            n = min(3, (total if i == SOURCES[lane] else 0) - debt)
            assert n >= 0
            if n > len(due):
                return None
            after[i] += n
            for dest in due[:n]:
                if dest is not None:
                    j, rank = dest
                    incoming[j].append(rank)
        for j, mail in enumerate(incoming):
            if mail:
                if not words[j].startswith(bytes(sorted(mail)), pos[j]):
                    return None
                after[j] += len(mail)
        return tuple(after)

    @lru_cache(None)
    def solve(pos, given, lane, idle, force_payment=False):
        if pos == end:
            assert given == (budget, budget)
            return (0, 0), frozenset({0})
        best = [budget + 1] * 2  # greater than any attainable count
        hits = set()
        for total in range(given[lane] + int(force_payment), budget + 1):
            after = step(pos, lane, total)
            if after is None or (idle and after == pos):
                continue
            grants = list(given)
            grants[lane] = total
            child, suffixes = solve(after, tuple(grants), 1 - lane, after == pos)
            if not suffixes:
                continue
            funded = total > given[lane]
            for k in (0, 1):
                cost = int(k == lane and funded)
                best[k] = min(best[k], cost + child[k])
            hit = lane == 0 and funded and words[5][pos[5]] == 1
            issue = sum(x < 3 for x in words[5][: pos[5]])
            hits.update(mask | (int(hit) << issue) for mask in suffixes)
        return tuple(best), frozenset(hits)

    if witness is None:
        return solve

    # The native replay asks for just one mask on a longer interval.
    # Seek one legal path without expanding every mask for that interval.
    lane, target = witness

    @lru_cache(None)
    def seek(pos, given, side, idle):
        if pos == end:
            assert given == (budget, budget)
            return ()
        for total in range(given[side], budget + 1):
            after = step(pos, side, total)
            if after is None or (idle and after == pos):
                continue
            add = total - given[side]
            if side == 0:
                i = sum(x < 3 for x in words[5][: pos[5]])
                for j, x in enumerate(words[5][pos[5] : after[5]]):
                    bit = bool(add and j == 0 and x == 1)
                    if bit != (i + j + 1 in target):
                        break
                else:
                    tail = seek(after, (total, given[1]), 1, after == pos)
                    if tail is not None:
                        return ((add, 0),) + tail
                continue
            tail = seek(after, (given[0], total), 0, after == pos)
            if tail is not None:
                return ((0, add),) + tail
        return None

    schedule = seek((0,) * 8, (0, 0), lane, False)
    seek.cache_clear()
    assert schedule
    plan = [(j, a, b) for j, (a, b) in enumerate(schedule) if a or b]
    t, a, b = plan[0]
    assert t in (0, 1)
    plan[0] = (0, a, b)
    return plan


def splice(path, h, slots, c):
    # Shift the cuts by one admission. No grant log or visit labels
    # form part of the target eight words.
    delta = (0, 0, 0, 0, 0, 1, 1, 0)
    next_h = D["advance"](h, delta)[0]
    assert D["advance"](h, tuple(x * 20 for x in delta))[0] == h
    assert D["advance"](next_h, tuple(x * 20 for x in delta))[0] == next_h
    for a, b, sizes in (
        (0, 1, 1),
        (1, 21, 2 ** (11 + 2 * c)),
        (1, 20, 2 ** (10 + 2 * c)),
    ):
        words = tuple(
            b"".join(bytes.fromhex(w[i]) for w in path[a:b]) for i in range(8)
        )
        solve = reader(words, h if a == 0 else next_h, slots, b - a)
        for lane in (0, 1):
            _, masks = solve((0,) * 8, (0, 0), lane, False)
            assert len(masks) == sizes
        solve.cache_clear()
    w = b"".join(bytes.fromhex(block[5]) for block in path[:20])
    issues = [j for j, v in enumerate(w) if v < 3]
    assert len(issues) == 39
    if c:
        assert w[0] == 1
    else:
        for j in (3, 24, 39):
            i = issues[j - 1]
            assert w[i] == 1 and w[i - 1] >= 3
            assert i + 1 == len(w) if j == 39 else w[i + 1] >= 3
    print("Independent choices in the shifted middle", 11 + 2 * c)


def minimum(words, h, slots, c):
    assert tuple(local_bound(words[i]) for i in SOURCES) == (
        (6, 15) if c == 0 else (10, 6)
    )
    solve = reader(words, h, slots, 20)
    for lane in (0, 1):
        opt, masks = solve((0,) * 8, (0, 0), lane, False)
        assert len(masks) == 2 ** (10 + 2 * c)
        hits = {mask.bit_count() for mask in masks}
        assert hits == set(range(11) if c == 0 else range(1, 14))
        assert opt == ((8, 15) if c == 0 else (11, 11))
        cuts = max(opt)
        if c == 1 and lane == 0:
            # Eleven common cuts would fund both sites at the initial cut.
            assert solve((0,) * 8, (0, 0), lane, False, True)[0] == (12, 11)
            cuts = 12
        plan = WITNESS[c, lane]
        assert len(plan) == cuts
        assert tuple(sum(row[j] > 0 for row in plan) for j in (1, 2)) == opt
        paid, marks = replay(h, slots, lane, plan)
        assert paid == words
        assert marks == ([12, 27, 33] if c == 0 else [1, 13, 16, 22, 28])
        print(
            "  starting lane",
            lane,
            "site minima",
            opt,
            "cuts",
            cuts,
            "possible hits",
            sorted(hits),
        )
    assert solve.cache_info().currsize < 2000
    solve.cache_clear()


def lotteries():
    """Compare three supplied laws of the grant marks at fixed books."""
    for k in (2, 4, 6, 8):
        words = list(product((0, 1), repeat=k))
        half = [w for w in words if sum(w) == k // 2]
        repeated = [words[0], words[-1]]
        for sample, variance, pair in (
            (words, Q(k, 4), Q(1, 4)),
            (repeated, Q(k * k, 4), Q(1, 2)),
            (half, 0, Q(k - 2, 4 * (k - 1))),
        ):
            n = len(sample)
            assert all(sum(col) * 2 == n for col in zip(*sample, strict=True))
            assert sum((sum(w) - Q(k, 2)) ** 2 for w in sample) / n == variance
            assert sum(w[0] * w[1] for w in sample) == n * pair


def check():
    lotteries()
    openings = B["archives"]()
    data = D["loads"](
        HERE / "cycles.json.gz",
        "e28c0ed162301200042b44fa5514c11dd88c4a62b44c1279f4c6e2832779f3fc",
    )
    sides = D["loads"](
        HERE / "bursts.json.gz",
        "580ed789164d5f43360bd77d4c19783694a652e85ac9f9f000d0c376093d0199",
    )
    assert [tuple(row[0]) for row in data] == B["KEYS"]
    for (key, _, path), (other, side, arcs) in zip(data, sides, strict=True):
        pr, _, _, c, _, _ = key
        assert key == other and tuple(side) == SIDE
        assert arcs[0][:3] == [0, 1 - c, 1] and arcs[0][4] == path[0]
        h = openings[tuple(key)]
        _, ticks = B["read"](h, path, pr, True)
        assert len(ticks) == 39
        assert [j for j, hit in enumerate(ticks, 1) if hit] == (
            [6] if c == 0 else [1, 7, 10, 13, 16, 22, 28, 34, 37]
        )
        words = tuple(
            b"".join(bytes.fromhex(block[i]) for block in path[:20]) for i in range(8)
        )
        print("Preparation", c, "reversed", pr, "recorded starting lane", 1 - c)
        minimum(words, h, D["PLAN"]["slots"](pr), c)
        splice(path, h, D["PLAN"]["slots"](pr), c)
        if c == 0:
            words = tuple(b"".join(bytes.fromhex(w[i]) for w in path) for i in range(8))
            for target in ((), (6,), (39,)):
                slots = D["PLAN"]["slots"](pr)
                plan = reader(words, h, slots, 40, (1, target))
                actual, found = replay(h, slots, 1, plan, 40)
                assert actual == words and tuple(found) == target


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
