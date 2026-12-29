"""Calibrate on a tree of actual tickets. Test the unused edge and both tours."""

from bisect import bisect_left
from collections import Counter, defaultdict
from pathlib import Path
import runpy

CIRCUIT = runpy.run_path(str(Path(__file__).with_name("circuit.py")))
mark = CIRCUIT["mark"]
groups = CIRCUIT["READER"]["groups"]
TREE = [(i, i+1) for i in range(5)] + [(i, i+6) for i in range(6)]


class Contacts:
    def __init__(self, row, arm):
        self.pages = groups(row, row["arms"][arm])
        self.sites = row["sites"]
        self.arrival = {}
        self.sent = defaultdict(list)
        for i, page in enumerate(self.pages):
            for k, (date, incoming, issues) in enumerate(page):
                for credit, ticket in enumerate(incoming, date-len(incoming)+1):
                    self.arrival[ticket] = (k, credit)
                for ticket in issues:
                    if ticket[1] in self.sites:
                        self.sent[i, self.sites.index(ticket[1])].append((k, ticket))
        self.offset = {0: 0}  # doubled turns
        self.calibrated = True
        for i, j in TREE:
            a = self.first(i, j)
            b = self.first(j, i)
            self.calibrated &= a + b == 1
            self.offset[j] = self.offset[i] + 1 - 2*a

    def first(self, i, j):
        k, t = self.sent[i, j][0]
        return self.arrival[t][0] - k

    def cost(self, i, j, k, end):
        return 2*(end-k) + self.offset[j] - self.offset[i]

    def test(self):
        edges = set()
        totals = Counter()
        for (i, j), messages in self.sent.items():
            for n, (k, ticket) in enumerate(messages):
                if not n and {i, j} == {0, 5}:
                    totals["withheld"] += self.cost(i, j, k, self.arrival[ticket][0]) == 1
                if 3 <= k <= 15:
                    edges.add((i, j))
                    end = self.arrival[ticket][0]
                    totals["tested"] += 1
                    totals["failed"] += self.cost(i, j, k, end) != 1
        assert len(edges) == 24
        totals["pilots"] = sum(self.pages[i][k][0] == 2*(k+1)
                               for i in (6, 8, 10) for k in range(3, 16))
        return totals

    def first_failure(self):
        return min((k for (i, j), messages in self.sent.items()
                    for k, ticket in messages if ticket in self.arrival
                    and self.cost(i, j, k, self.arrival[ticket][0]) != 1), default=None)

    def outward(self, reading):
        """Test the short route on the ring, without selecting it from timings."""
        for k, actual in enumerate(reading["actual"]):
            for j, first in enumerate(actual):
                i = 2*(k % 3)
                end = 2*j
                group = 3+k
                waits = 0
                route = [(i+s+1) % 6 for s in range((end-i) % 6)] + [end+6]
                for v in route:
                    sent, ticket = next((s, t) for s, t in self.sent[i, v] if s >= group)
                    waits += sent-group
                    group, credit = self.arrival[ticket]
                    i = v
                yield waits, credit-first

    def tours(self, pairs):
        """For each hop, identify the first direct payment and native report."""
        for i in (0, 2, 4):
            for phase in range(3):
                for lap in range(2):
                    for orders in [(1,), (-1,), (1, -1), (-1, 1)]:
                        start = k = mark(i, phase, lap)
                        paid, skips, missed, later = 0, 0, 0, 0
                        u = i
                        for direction in orders:
                            for _ in range(6):
                                v = (u+direction) % 6
                                date = self.pages[u][k][0]
                                line = pairs[u][int(direction < 0)]
                                index = bisect_left(line, date)
                                first = index+1
                                sent, ticket = next((s, t) for s, t in self.sent[u, v] if s >= k)
                                group, credit = self.arrival[ticket]
                                paid += sent-k
                                skips += line[index] > date
                                missed += first != credit
                                k = next(q for q, (d, _, _) in enumerate(self.pages[v])
                                         if d >= first)
                                later += k != group
                                u = v
                        yield (k-start-paid, 3*len(orders), skips, missed, later)


if __name__ == "__main__":
    data = list(CIRCUIT["load"]())
    for arm in data[0][1]:
        count, trials = Counter(), Counter()
        for row, readings in data:
            c = Contacts(row, arm)
            count.update(c.test())
            count["calibrated"] += c.calibrated
            for net, expected, skips, missed, later in c.tours(readings[arm]):
                trials.update(tours=1, failed=int(net != expected),
                              skips=skips, missed=missed, later=later)
        print(arm, dict(count), dict(trials))
