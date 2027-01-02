"""Compare two intervals on passive markers. See LISTENER.md."""

from bz2 import decompress
from collections import Counter, defaultdict
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
A = run_path(str(HERE / "acquire_listener.py"))
K = A["K"]
DIGEST = "f35255b37f60cedfaff7eebd1c6b95736dc12bf92393381b38101c47f1be569c"
M, N = 5084, 5088
L, R = 4224, 4228
X, Y = 4433, 4437
P, Q = 64, 128  # mask bits 8,16 shifted above the three operation bits


def replay(links, slots, state, grants, posts, lane, limit=None):
    # Rebuild the payments. Record the exact issue paired with each receipt.
    words = defaultdict(bytearray)
    matched = {}
    active = set(grants)
    for u, n in grants.items():
        state[u][0] += n
    turn = 0
    while active and (limit is None or turn < limit):
        incoming = defaultdict(list)
        for u in list(active):
            if u % 2 != lane:
                continue
            m, d, b = state[u]
            for _ in range(min(m - 1, 3)):
                v = links[u][d]
                if v in links:
                    incoming[v].append((u, b, len(words[u])))
                words[u].append(d + 8 * b)
                d = (d + 1) % 3
                m -= 1
            state[u][:2] = m, d
            if m < 2:
                active.remove(u)
        for u, arrivals in incoming.items():
            for v, b, i in sorted(arrivals, key=lambda x: slots[u].index(x[0])):
                matched[u, len(words[u])] = (v, i)
                words[u].append(3 + slots[u].index(v) + 8 * b)
                state[u][0] += 1
                state[u][2] |= b
            if state[u][0] > 1:
                active.add(u)
        lane ^= 1
        turn += 1
    if limit is not None:
        assert turn == limit
    assert [[u, words[u].hex()] for u in sorted(words)] == posts
    return words, matched, lane


def first(w, u, op, bit):
    return next(i for i, x in enumerate(w[u]) if x % 8 == op and x & bit)


def date(w, slots, u, i):
    left = max((t + 1 for t in range(i) if w[u][t] % 8 < 3), default=0)
    right = next(t for t in range(i + 1, len(w[u])) if w[u][t] % 8 < 3)
    tick = slots[u].index(K) + 3
    assert sum(x % 8 == tick for x in w[u][left:right]) == 1
    return sum(x % 8 == tick for x in w[u][:right])


def ancestors(w, matched, edge, bit):
    # Only paths carrying the specified marker. Earlier unmarked payments
    # can affect service but cannot have contributed this label.
    found = set()
    todo = [edge]
    while todo:
        u, i = todo.pop()
        if (u, i) in found:
            continue
        assert w[u][i] & bit
        found.add((u, i))
        for j, x in enumerate(w[u][:i]):
            if x % 8 >= 3 and x & bit:
                todo.append(matched[u, j])
    return found


def measure(w, matched, links, slots, mute, arm):
    dates = []

    def intake(u, v, b):
        return first(w, u, 3 + slots[u].index(v), b)

    def sent(v, u, b):
        return first(w, v, links[v].index(u), b)

    for u, v in ((L, X), (R, Y)):
        for b, source in ((P, M), (Q, N)):
            if mute and b == Q:
                assert not any(x & b for x in w[u])
                continue
            i = intake(u, v, b)
            j = sent(v, u, b)
            assert matched[u, i] == (v, j)
            dates.append(date(w, slots, u, i))
            if 4646 in arm:
                if b == Q:
                    assert i == intake(u, v, P)
                continue
            origin = ancestors(w, matched, (v, j), b)
            assert {t for h, t in origin if h == source} == {1}
            assert links[source][w[source][1] % 8] == 4865
            assert (4865, sent(4865, 4646, b)) in origin
            if v == X:
                assert j == (9 if b == P else 21)
                assert sum(k % 8 < 3 for k in w[X][:j]) == (4 if b == P else 10)
            if v == Y and b == Q and not arm:
                a = intake(Y, 4646, b)
                d = intake(Y, R, b)
                assert a < d < j
                assert not any(
                    t == K for t, _ in ancestors(w, matched, matched[Y, a], b)
                )
                assert any(t == K for t, _ in ancestors(w, matched, matched[Y, d], b))
    if 4646 not in arm:
        expected = (
            [9, 14, 10, 14]
            if 4650 in arm
            else ([10, 14, 11, 14] if arm else [10, 14, 9, 18])
        )
        assert dates == (expected[::2] if mute else expected)
        if 4650 not in arm:
            # The second payment to 4228 either carries the bit or misses it.
            j = [t for t, x in enumerate(w[Y]) if x % 8 == links[Y].index(R)][1]
            assert (j < intake(Y, 4646, P)) == bool(arm)
            assert bool(w[Y][j] & P) == (not arm)
    return dates


def check():
    assert sha256((HERE / "LISTENER_PLAN.md").read_bytes()).hexdigest() == A["PLAN"]
    raw = decompress(A["FILE"].read_bytes())
    assert sha256(raw).hexdigest() == DIGEST
    sink, links, hand, _, loads, menu, _ = A["R"]["A"]["load"]()
    ref = {}
    for (mute, rev), row in zip(
        product((False, True), repeat=2), json.loads(raw), strict=True
    ):
        assert row[:4] == [474962, mute, rev, [6278, 5382, 894, M, N]]
        slots = {
            u: sorted((x for x in vs if x != sink), reverse=rev)
            for u, vs in links.items()
        }
        bits = dict(zip(row[3], (1, 2, 4, 8, 0 if mute else 16), strict=True))
        base = {u: [int(u not in loads), hand[u], bits.get(u, 0)] for u in links}
        lane = 0
        grants = [menu["low"]] + [Counter(g) for g in A["R"]["common"]()]
        for g, posts in zip(grants, row[4], strict=True):
            words, _, lane = replay(links, slots, base, g, posts, lane)
            assert M not in words and N not in words
        assert sum(m == 0 for m, _, _ in base.values()) == 59
        by_arm = {}
        for (n, arm), (budget, group, posts) in zip(
            A["settings"](), row[5], strict=True
        ):
            assert (n, arm) == (budget, group)
            state = {u: s.copy() for u, s in base.items()}
            for u in arm:
                assert state[u][0] == 0
                state[u][0] = 1
            w, matched, _ = replay(links, slots, state, {K: n}, posts, 1, 40)
            assert sum(x % 8 < 3 for x in w[K]) == 60
            readings = measure(w, matched, links, slots, mute, arm)
            key = tuple(arm)
            assert readings == ref.setdefault((mute, key), readings)
            # Same history under a different budget. Muting removes just one bit.
            stripped = {u: bytes(x & ~Q for x in t) for u, t in w.items()}
            assert stripped == ref.setdefault((rev, key, "stripped"), stripped)
            a = bytes(w[X][:22])
            assert a == by_arm.setdefault(key, a)
        u, v = by_arm[4230,], by_arm[4650,]
        assert Counter(u[9:21]) == Counter(v[9:21])
        assert v == by_arm[4230, 4650]
        op = links[X].index(4642)
        back = 3 + slots[X].index(4642)
        assert [x % 8 for x in u].index(back) < next(
            i for i, x in enumerate(u) if i >= 10 and x % 8 == op
        )
        assert [x % 8 for x in v].index(back) > next(
            i for i, x in enumerate(v) if i >= 10 and x % 8 == op
        )
        if not rev:
            assert u != v and u == v[:11] + v[11:13][::-1] + v[13:]
    print(
        "From 4433 and 4437, blank and one unit at 4650:",
        ref[False, ()],
        ref[False, (4650,)],
    )
    print("128 native trials, two budgets, both orders, one marker muted as control.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
