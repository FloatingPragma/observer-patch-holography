"""Certify the 21-pilot translation independently of the forecast. See PILOT_PERIOD.md."""

from collections import Counter
from itertools import combinations_with_replacement, product
from pathlib import Path
from runpy import run_path

ROOT = Path(__file__).resolve().parents[2] / "rhythm"
P = run_path(str(ROOT / "frequency/local/transfer/prompt.py"))
RATES = run_path(str(ROOT / "clocks/read.py"))["RATES"]
D, V = P["D"], P["V"]


def certify(initial, slots, first, prep):
    # The single grants clear separately. Balances omit the retained unit.
    hands, paid, _ = P["X"]["RUN"](D, slots, initial, prep)
    side = paid[-1][0] if paid else first
    balance = [0, 300] + [0] * 36
    due = {0: (2, 300), 32: (54, 2)}
    credits = [0] * 38
    issues = [0] * 38
    pilot = 0
    steps = 0
    cuts = []
    replies = []
    gaps = []
    while pilot < 134:
        assert any(balance)
        if side == 0 and pilot >= 105:
            # The next three payments include exactly one pilot to 11.
            assert not due and balance[0] >= 3
            key = (side, tuple(hands), tuple(balance[2:]))
            cuts.append((key, steps, tuple(balance[:2]), tuple(issues)))
        incoming = [0] * 39
        to11 = []
        for u in range(side, 38, 2):
            n = min(balance[u], 3)
            if u < 2 and u not in due:
                assert n == 3
            balance[u] -= n
            issues[u] += n
            for _ in range(n):
                v = D[u][hands[u]]
                hands[u] = (hands[u] + 1) % 3
                incoming[v] += 1
                if v == 11:
                    to11.append(u)
        if 0 in to11:
            pilot += 1
            if pilot >= 106:
                assert len(set(to11)) == len(to11)
                assert set(to11) <= {0, 14, 18}
                replies.append((14 in to11, 18 in to11))
                gaps.append(issues[11])
        side = 1 - side
        steps += 1
        for v in range(side, 38, 2):
            balance[v] += incoming[v]
            credits[v] += incoming[v]
            if v in due and credits[v] >= due[v][0]:
                balance[v] += due.pop(v)[1]

    assert len(cuts) == 29
    seed = next(i for i in range(7) if cuts[i][0] == cuts[i + 7][0])
    assert min(cuts[0][2]) >= 29 * 3
    for i in range(seed, 22):
        key, step, fuel, counts = cuts[i]
        state, end, left, posts = cuts[i + 7]
        assert state == key and end - step == 14
        assert all(left[j] == fuel[j] - 6 for j in (0, 1))
        assert all(posts[u] == counts[u] + RATES[u] for u in V)

    # Verify any earlier payments that the later cycle cannot establish.
    if seed:
        assert prep == (15, 25) and seed == 2
        assert replies[:2] == replies[7:9] == [(True, True), (False, False)]
        early, late = cuts[0][0], cuts[7][0]
        assert early[2] == late[2]
        assert [u for u in V if early[1][u] != late[1][u]] == [23, 34]
    # Direct check up to and including the closing pilot at 134.
    assert len(replies) == 29 and replies[7:] == replies[:-7]
    assert all(sum(t[j] for t in replies[:7]) == 4 for j in (0, 1))
    for i in range(28):
        assert gaps[i + 1] - gaps[i] == 1 + sum(replies[i])
    return seed + 106, min(cuts[0][2])


def check():
    _, slots, initial, first, _, _ = next(r for r in P["T"]["cases"]() if r[0] == 1744)
    starts = [p for k in range(3) for p in combinations_with_replacement(V, k)]
    added = [p + (u,) for p, u in product(((2, 10), (34, 37)), V)]
    assert len(starts) == 780 and len(added) == 76
    for panel in (starts, added):
        marks, funds = zip(*(certify(initial, slots, first, p) for p in panel))
        assert Counter(marks) == ({106: 779, 108: 1} if panel is starts else {106: 76})
        print(
            len(panel),
            "first returns from",
            Counter(marks),
            "least balance",
            min(funds),
        )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
