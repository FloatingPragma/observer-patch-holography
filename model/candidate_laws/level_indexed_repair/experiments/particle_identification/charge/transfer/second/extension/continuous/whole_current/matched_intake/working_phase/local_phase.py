"""Decode a five-home cyclic position from C's own positive issue/receipt sequence."""

from collections import Counter
import gzip
import json
from itertools import combinations
from math import gcd
from pathlib import Path

HERE = Path(__file__).resolve().parent
STRIP = (32674321, 32674416, 32674423, 32674418, 32674429)
C, W = STRIP[:2]
N = 144


def load(filename):
    return json.loads(gzip.decompress((HERE / filename).read_bytes()))


def paid_sequence(panel, trial):
    doors, priority = panel["neighbours"], panel["priority"]
    latest, credits, issues = {}, {}, {}
    events = {u: [] for u in STRIP}

    def record(row):
        u, v, debit, credit, side, slot = row
        assert doors[str(u)][side] == v and priority[str(v)][slot - 3] == u
        assert slot in (3, 4, 5) and side in (0, 1, 2)
        assert (
            debit == issues.get(u, debit - 1) + 1
            and credit == credits.get(v, credit - 1) + 1
        )
        latest[u], issues[u], credits[v] = side, debit, credit
        if u in events:
            events[u].append(("pay", v))
        if v in events:
            events[v].append(("receive", u))

    for group in ("incoming", "enrollment", "emitter_setup"):
        for row in trial[group]:
            record(row)

    def state():
        return tuple(doors[str(u)][latest[u]] for u in STRIP)

    states = [state()]
    groups = {u: [] for u in STRIP}
    for feed, science in trial["pulses"]:
        for row in feed:
            record(row)
        starts = {u: len(events[u]) for u in STRIP}
        u = feed[0][1] if feed else C
        for row in science:
            # The one surplus issues through the next door in cyclic order.
            assert row[0] == u and u in STRIP and row[4] == (latest[u] + 1) % 3
            record(row)
            u = row[1]
        assert u not in STRIP
        for station, start in starts.items():
            groups[station].append(tuple(events[station][start:]))
        states.append(state())
    return states, groups


def coarse_moduli():
    # Both composite readings are exact in a quotient of the calibrated ring.
    for m in (j for j in range(1, N + 1) if N % j == 0):
        classes = {}
        for u in range(N):
            for d in range(N):
                key = ((2 * u + d) % m, (u + 2 * d) % m)
                classes.setdefault(key, set()).add((u % 3, d % 3))
        assert all(len(s) == 1 for s in classes.values()) == (m % 9 == 0)
        if not m % 9:
            # Division here is of nonnegative representatives modulo nine.
            for (P, R), values in classes.items():
                assert values == {(((2 * P - R) % 9) // 3, ((2 * R - P) % 9) // 3)}
        else:
            h = m // gcd(m, 3)
            assert 3 * h % m == 0 and h % 3 != 0


def verify():
    training, held = load("books.json.gz"), load("local_books.json.gz")
    for priority in ("0", "1"):
        panel = training[priority]
        trial = panel["calibration"]["cycle"]
        states, groups = paid_sequence(panel, trial)
        assert (
            len(states) == N + 1 and states[-1] == states[0] and len(set(states)) == N
        )
        assert all(not f for f, _ in trial["pulses"])
        c = groups[C]
        assert Counter(map(len, c)) == {1: 123, 3: 21}
        words = [sum(c[i:] + c[:i], ()) for i in range(N)]
        bits = [tuple(op for op, peer in w) for w in words]
        assert len({w[:182] for w in bits}) == N
        collisions = [
            (i, j)
            for i, j in combinations(range(N), 2)
            if bits[i][:181] == bits[j][:181]
        ]
        assert collisions == [(23, 78)] and words[23][:181] == words[78][:181]
        assert words[23][181] == ("pay", 33360904) and words[78][181] == ("receive", W)
        admissions = []
        for i in range(N):
            length = 0
            for purchases, g in enumerate(c[i:] + c[:i], 1):
                length += len(g)
                if length >= 182:
                    admissions.append(purchases)
                    break
        assert min(admissions) == 140 and max(admissions) == 142
        # The first C-only stroke writes nothing at any of the other four.
        for other in STRIP[1:]:
            assert groups[other][0] == ()
            assert sum(groups[other], ()) == sum(
                groups[other][1:] + groups[other][:1], ()
            )
        challenge = held[priority]
        assert (
            challenge["neighbours"] == panel["neighbours"]
            and challenge["priority"] == panel["priority"]
        )
        for target, feeds in ((23, (1, 1, 1, 1, 1, 2)), (78, (0, 1, 1, 2, 2, 4))):
            test = challenge["cases"]["AA"][f"offset-{target}"]
            assert [f[0][1] for f, _ in test["pulses"][:6]] == [STRIP[j] for j in feeds]
            for feed, _ in test["pulses"][:6]:
                assert len(feed) == 3 and all(r[0] == feed[0][0] for r in feed)
                assert all(r[1] not in STRIP for r in feed[1:])
            assert len(test["pulses"]) == 6 + N and all(
                not f for f, _ in test["pulses"][6:]
            )
            seen, actual = paid_sequence(challenge, test)
            assert seen[6:] == [states[(target + j) % N] for j in range(N + 1)]
            assert sum(actual[C][6:], ()) == words[target]
    coarse_moduli()
    print(
        "182 fresh pay/receive bits at C identify all 144 starts. Starts 23 and 78 agree for 181 even with payer/payee identities."
    )
    print(
        "Two equal-cost fresh native preparations predict the distinct 182nd entries. Modulo nine suffices for fractional parts."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    verify()
