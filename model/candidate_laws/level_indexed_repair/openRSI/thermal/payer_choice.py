"""Verify two reversals, including the start controls, with signed contact records."""

from pathlib import Path
from runpy import run_path
from collections import Counter

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE / "rate_transfer.py"))
D, S = R["D"], R["S"]
SAME = {10, 8, 38, 40}
# One side of the working contact graph.


class Replay:
    def __init__(self, rev, cmd):
        self.rev = rev
        self.hand = dict(zip(D, S["START"][cmd], strict=True))
        self.surplus = Counter()
        self.w = {u: bytearray() for u in D}
        self.active = True

    def snapshot(self):
        return [t.hex() for t in self.w.values()]

    def visit(self):
        incoming = {u: set() for u in D}
        for u in D:
            if (u in SAME) != self.active:
                continue
            for _ in range(min(self.surplus[u], 3)):
                self.surplus[u] -= 1
                k = self.hand[u]
                self.hand[u] = (k + 1) % 3
                v = D[u][k]
                self.w[u].append(k)
                if v:
                    assert (v in SAME) != self.active and u not in incoming[v]
                    incoming[v].add(u)
        for v, neighbours in incoming.items():
            for u in sorted(neighbours, reverse=self.rev):
                self.surplus[v] += 1
                self.w[v].append(3 + S["SLOTS"][self.rev, v].index(u))
        self.active = not self.active

    def until(self, mark=None):
        for _ in range(1000):
            if mark is None:
                if not any(self.surplus.values()):
                    return
            elif len(self.w[10]) >= mark:
                assert len(self.w[10]) == mark
                return
            self.visit()
        raise AssertionError("No stop")

    def signed(self, u):
        return tuple(
            -D[u][i] if i < 3 else S["SLOTS"][self.rev, u][i - 3] for i in self.w[u]
        )


def check_starts():
    source = HERE / "delay_trials.json.gz"
    if not source.exists():
        source = HERE.parent / "phase_marks/delay_trials.json.gz"
    ((key, _, trials),) = R["read"](
        source, "015d61c2152ac278b51e9b632c46aefff0b5def893b2bace691973cdee08e5dc"
    )
    assert key == [True, 0, 0, 0, 113, 118]
    for point in (None, 176, 177):
        trial = Replay(True, 0)
        trial.surplus[10] = 66
        trial.until(114)
        trial.surplus[10] += 35
        if point:
            trial.until(point)
            assert len(trial.w[23]) == point - 54
            trial.surplus[10] += 1
        trial.until()
        assert (trial.snapshot() == trials[35][1]) == (point is None)
        assert (trial.snapshot() == trials[36][1]) == (point == 176)
        order = point == 176
        assert trial.signed(10)[176:179] == ((-3, -23, 23) if order else (-3, 23, -23))
        assert trial.signed(23)[122:125] == ((38, 10, -10) if order else (38, -10, 10))
    print(
        "Late grant at 176 reproduces choice 36. Waiting to 177 reverses the final order."
    )


def compare(key, n, arms, remote, cycle):
    rev, _, _, cmd, _, _ = key
    assert n == ((16, 14) if remote else (8, 9))[cmd]
    assert len(arms) == 2
    pair = (8, 3) if remote else (10, 23)
    donors = (19, 10) if remote else (10, 23)
    full = []
    for arm, (prefix, after) in enumerate(arms):
        bank = Replay(rev, cmd)
        for row in cycle[:n]:
            bank.surplus[10] += 1
            bank.until()
            assert bank.snapshot() == row
            bank.w = {u: bytearray() for u in D}
        first, second = donors[arm], donors[1 - arm]
        bank.surplus[first] = 1
        if remote:
            bank.active = first in SAME
            bank.visit()
            assert sum(map(len, bank.w.values())) == 2
        else:
            bank.until()
        assert bank.snapshot() == prefix
        bank.surplus[second] += 1
        bank.until()
        assert bank.snapshot() == after
        full.append({u: bank.signed(u) for u in D})
    for i, u in enumerate(D):
        if u not in pair:
            assert arms[0][1][i] == arms[1][1][i]
    x, y = pair
    assert all(full[0][u] == full[1][u] for u in D if u not in pair)
    for u, peer in (pair, pair[::-1]):
        a, b = (book[u] for book in full)
        assert Counter(a) == Counter(b)
        assert [k for k in a if k <= 0] == [k for k in b if k <= 0]
        assert ([k for k in a if k > 0] == [k for k in b if k > 0]) == (
            rev or not remote
        )
        j = 1 if remote else 0
        assert a[j + 1] == (peer if u == x else -peer)
        assert b[j + 1] == (-peer if u == x else peer)
    if remote:
        for k, book in enumerate(full):
            # The earlier site's second receipt precedes the dispatch
            # causing the later site's second receipt.
            early, late = (y, x) if k == 0 else (x, y)
            assert book[early][2] == -late and book[late][2] == early
            assert book[late][1] == -early
            assert book[early][:2].count(late) == 1
            assert tuple(v > 0 for v in book[early]) == (True, True, False, False)
            assert tuple(v > 0 for v in book[late]) == (True, False, True, False)
            if rev:
                assert (book[x][0], book[y][0]) == (19, 10)
    else:
        assert [book[x][:2] for book in full] == [(-23, 23), (23, -23)]
        assert [book[y][:2] for book in full] == [(10, -10), (-10, 10)]


def opportunities(key, cycle):
    # Classify starts from the measured issue slots through each clearance.
    rev, _, _, cmd, _, _ = key
    state = Replay(rev, cmd)
    starts = []
    for j, row in enumerate(cycle[:1040]):
        if all(D[u][state.hand[u]] == v for u, v in ((19, 8), (10, 3), (8, 3), (3, 8))):
            starts.append(j)
        state.surplus[10] = 1
        state.until()
        assert state.snapshot() == row
        state.w = {u: bytearray() for u in D}
    assert len(starts) == 17 and starts[0] == (16, 14)[cmd]


def check():
    check_starts()
    cycles = {
        tuple(k): s
        for k, s, _ in R["read"](
            "cycles.json.gz",
            "e28c0ed162301200042b44fa5514c11dd88c4a62b44c1279f4c6e2832779f3fc",
        )
    }
    jobs = R["read"](
        "payer_choice.json.gz",
        "dfee0c123a3c77e08fd082f88758f13f1c0414991b9a17283d112c00b265d1e6",
    )
    assert [tuple(row[0]) for row in jobs] == list(cycles) and len(jobs) == 4
    for k, direct, remote in jobs:
        opportunities(k, cycles[tuple(k)])
        for flag, (n, arms) in enumerate((direct, remote)):
            compare(k, n, arms, flag, cycles[tuple(k)])
    print("16 continuations. At 8 and 3 the second receipts change order.")
    print(
        "Both payer lists agree for reversed priority and differ for ordinary priority."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    check()
