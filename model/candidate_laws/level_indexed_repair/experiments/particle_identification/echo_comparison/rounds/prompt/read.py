"""Compare two local echo counters. All input is signed payment words."""
from bisect import bisect_left
from collections import defaultdict
from gzip import decompress
from hashlib import sha256
from itertools import groupby
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
W = 146
PARTNERS = (151, 157, 781)
PILOTS = {146: PARTNERS, 151: (144, 148), 157: (132, 158), 781: (782,)}
DIGEST = "3f55f19c5c179ba2f4c394b7e41d47dde96da8b18bc8e58c66d09b9ffafe3a92"


class Books:
    def __init__(self, words):
        self.sent = defaultdict(list)
        self.received = defaultdict(list)
        self.order = defaultdict(list)
        self.end = {}
        for address, word in words.items():
            u = int(address)
            ends = [0]
            for incoming, block in groupby(word, key=lambda x: x < 0):
                contacts = [abs(x)-1 for x in block]
                assert 1 <= len(contacts) <= 3
                if incoming:
                    assert len(set(contacts)) == len(contacts)
                    ends.append(ends[-1]+len(contacts))
                    for v in contacts:
                        self.received[v, u].append(len(ends)-1)
                else:
                    for v in contacts:
                        row = self.sent[u, v]
                        self.order[u].append((v, len(row)))
                        row.append(len(ends)-1)
            self.end[u] = ends
        for (u, v), out in self.sent.items():
            if v in self.end:
                assert len(out) == len(self.received[u, v])
                assert len(set(out)) == len(out)

    def tick(self, x, other, start):
        """Name the reply ticket without looking up its arrival at x."""
        for y in PILOTS[x]:
            if y == other:
                continue
            sends = self.sent[x, y]
            i = bisect_left(sends, start)
            if i == len(sends) or sends[i] != start:
                continue
            turn = self.received[x, y][i]
            replies = self.sent[y, x]
            j = bisect_left(replies, turn)
            if j < len(replies) and replies[j] == turn:
                return y, j
        return None

    def calls(self, v, launch=None):
        """No V-to-W receiving index. Open a pilot endpoint only to continue."""
        for i, start in enumerate(self.sent[W, v]):
            if not start or (launch is not None and i != launch):
                continue
            local = start
            remote = self.received[W, v][i]
            m = 0
            while (pilot := self.tick(W, v, local)) is not None:
                y, k = pilot
                row = self.sent[v, W]
                j = bisect_left(row, remote)
                if j < len(row) and row[j] == remote:
                    yield i, m, j, y, k
                far = self.tick(v, W, remote)
                if far is None:
                    break
                z, n = far
                local = self.received[y, W][k]
                remote = self.received[z, v][n]
                m += 1

    def control(self, v):
        """Try all intakes, and separately the first possible answer."""
        total = wrong = first = late = 0
        example = None
        for i, start in enumerate(self.sent[W, v]):
            if not start:
                continue
            turn = self.received[W, v][i]
            row = self.sent[v, W]
            j = bisect_left(row, turn)
            if j < len(row):
                first += 1
                late += self.received[v, W][j] != start+1
            for n in range(j, len(row)):
                total += 1
                actual = self.received[v, W][n]
                expected = start+1+row[n]-turn
                if expected != actual:
                    wrong += 1
                    if example is None:
                        example = (i+1, n+1, start, turn, row[n], expected, actual)
        return total, wrong, example, first, late

    def overtakes(self):
        """Select alternating winners on disjoint launch and reply intervals."""
        order = [(v, i) for v, i in self.order[W] if v in (151, 781)]
        last = 0
        winner = None
        selected = []
        for (u, i), (v, j) in zip(order, order[1:]):
            if u == v or winner == v or self.sent[W, u][i] < last:
                continue
            a = bisect_left(self.sent[u, W], self.received[W, u][i])
            b = bisect_left(self.sent[v, W], self.received[W, v][j])
            if a == len(self.sent[u, W]) or b == len(self.sent[v, W]):
                continue
            late = self.received[u, W][a]
            early = self.received[v, W][b]
            if late > early:
                winner, last = v, late
                selected.append((u, i+1, v, j+1, late, early))
        return selected


def audit():
    raw = decompress((HERE / "962053.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == DIGEST
    primary, reverse = json.loads(raw)
    assert primary["tape"] != reverse["tape"]
    a, b = [Books(case["words"]) for case in (primary, reverse)]
    assert a.order == b.order and a.end == b.end
    assert a.received == b.received and a.sent == b.sent
    drift = run_path(str(HERE / "drift.py"))
    drift["audit"](a)
    drift["audit"](b)
    # Launches, covered launches, comparisons, returns, covered returns, max remote ticks.
    expected = {151: (409, 88, 287, 509, 99, 16), 157: (408, 90, 368, 432, 93, 24),
                781: (408, 62, 77, 284, 49, 2)}
    controls = {151: (105053, 95776, 408, 93), 157: (86283, 75927, 408, 139),
                781: (58549, 57374, 408, 203)}
    for v in PARTNERS:
        calls = list(a.calls(v))
        assert calls == list(b.calls(v))
        assert calls and len(set(calls)) == len(calls)
        for start, depth, j, y, k in calls:
            assert a.received[v, W][j] == a.received[y, W][k]
            assert a.received[v, W][j] == a.sent[W, v][start]+depth+1
        top = max(calls, key=lambda call: call[1])
        i, m, j, y, k = top
        result = (sum(t > 0 for t in a.sent[W, v]), len({r[0] for r in calls}), len(calls),
                  len(a.sent[v, W]), len({r[2] for r in calls}), m)
        assert result == expected[v] and m >= 2 and any(r[1] == 0 for r in calls)
        if v == 157:
            assert top == (1, 24, 23, 151, 25) and a.received[v, W][j] == 26
        total, wrong, example, first, late = a.control(v)
        assert (total, wrong, first, late) == controls[v]
        print(v, result, "longest", i+1, m, j+1, y, k+1, a.received[v, W][j],
              "first missed intake", example)
    races = a.overtakes()
    assert races == b.overtakes() and len(races) == 35 >= 18
    assert all(late == early+1 for *_, late, early in races)
    print("alternations", len(races), races[:5])


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    audit()
