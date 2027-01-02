"""Read the last outgoing door at each station. No arrival dates or trajectories."""

from itertools import combinations_with_replacement


def operator(chart, scale):
    """Propose integer entries by elimination, then certify every column exactly."""
    n = len(chart)
    rows = []
    for u, row in enumerate(chart):
        a = [0.0]*(2*n)
        a[u], a[u+n] = 3.0, float(scale)
        for v in row:
            if v < n:
                a[v] -= 1
        rows.append(a)
    for i, row in enumerate(rows):
        pivot = row[i]
        row[:] = [x/pivot for x in row]
        for j, other in enumerate(rows):
            x = other[i]
            if j != i and x:
                other[:] = [a-x*b for a, b in zip(other, row, strict=True)]
    inverse = [[round(x) for x in row[n:]] for row in rows]
    for u, row in enumerate(chart):
        for j in range(n):
            value = 3*inverse[u][j]-sum(inverse[v][j] for v in row if v < n)
            if value != scale*int(u == j):
                raise ValueError("The proposed inverse fails the integer check")
    return inverse


def totals(row, sites):
    return sum(row[i] for i in sites)


class Reader:
    """A fixed linear calibration from labelled links and opening door readings."""

    def __init__(self, chart, initial, taps, scale):
        self.n = n = len(chart)
        if len(initial) != n or any(v not in (0, 1, 2) for v in initial):
            raise ValueError("One calibrated door per worker required")
        self.initial = initial
        self.chart = chart
        self.scale = scale
        self.green = operator(chart, scale)
        self.length = list(map(sum, zip(*self.green, strict=True)))
        self.taps = taps
        self.rows = [self.green[t] for t in taps]
        self.signatures = [tuple(row[i] % scale for row in self.rows) for i in range(n)]
        self.zero = (0,)*len(taps)
        self.pairs = {}
        self.moves = {}
        for a, b in combinations_with_replacement(range(n+1), 2):
            sites = tuple(i for i in (a, b) if i < n)
            key = self.signature(sites)
            if key in self.pairs:
                raise ValueError("Two possible launch lists have the same reading")
            self.pairs[key] = sites
        for a in range(n):
            for b in range(n+1):
                if a != b:
                    target = () if b == n else (b,)
                    key = self.subtract(self.signatures[a], self.signature(target))
                    assert key != self.zero and key not in self.moves
                    self.moves[key] = ((a,), target)

    def signature(self, sites):
        return tuple(totals(row, sites) % self.scale for row in self.rows)

    def subtract(self, x, y):
        return tuple((a-b) % self.scale for a, b in zip(x, y, strict=True))

    def observe(self, last):
        """Return the residual directed tickets without any complete laps."""
        remainder = {}
        debits, credits = [], []
        for u, (a, b) in enumerate(zip(self.initial, last, strict=True)):
            if b not in (0, 1, 2):
                raise ValueError("Invalid door")
            if a == b:
                continue
            r = (b-a) % 3
            remainder[u] = r
            for k in range(1, r+1):
                debits.append(u)
                v = self.chart[u][(a+k) % 3]
                if v < self.n:
                    credits.append(v)
        key = self.subtract(self.signature(debits), self.signature(credits))
        return key, remainder, debits, credits

    def destinations(self, observation, grants):
        key = self.subtract(self.signature(grants), observation[0])
        return self.pairs[key]

    def turns(self, observation, grants, outstanding, reader):
        _, _, debits, credits = observation
        row = self.length if reader is None else self.green[reader]
        num = (totals(row, grants)+totals(row, credits)
               -totals(row, outstanding)-totals(row, debits))
        q, residual = divmod(num, self.scale)
        if residual:
            raise ValueError("Nonintegral turn count")
        return q

    def count(self, observation, grants, outstanding, reader=None):
        """Total issues, or tickets addressed to one specified receiver."""
        q = self.turns(observation, grants, outstanding, reader)
        if q < 0:
            raise ValueError("Negative turn count")
        _, remainder, debits, _ = observation
        if reader is None:
            return 3*q+len(debits)
        return 3*q+remainder.get(reader, 0)+outstanding.count(reader)-grants.count(reader)

    def single(self, observation):
        """Without launch, destination or arrival count. Zero denotes a return."""
        key = observation[0]
        if key == self.zero:
            # Only the net input matters for counts. Equal endpoints cancel.
            return None, self.count(observation, (), ())
        src, dst = self.moves[key]
        return (src, dst), self.count(observation, src, dst)

    def tickets(self, observation, grants, outstanding, payer, recipient):
        """Multiplicity on one registered direction, from the two end readings."""
        total = (self.count(observation, grants, outstanding, payer)
                 +grants.count(payer)-outstanding.count(payer))
        turns, remainder = divmod(total, 3)
        offset = (self.chart[payer].index(recipient)-self.initial[payer]-1) % 3
        return turns+int(offset < remainder)

    def incoming(self, reports, grants, u):
        """Two releases. Return every payer's contribution and the number of fits."""
        if reports[u] is not None or len(grants) != 2:
            raise ValueError("Two launch sites and a missing receiver required")
        last = list(reports)
        solutions = []
        rejected = 0
        wanted = self.signature(grants)
        for door in range(3):
            last[u] = door
            obs = self.observe(last)
            active = self.pairs.get(self.subtract(wanted, obs[0]), ())
            if u in active:
                if self.turns(obs, grants, active, u) < 0:
                    rejected += 1
                    continue
                row = {v: self.tickets(obs, grants, active, v, u)
                       for v in self.chart[u] if v < self.n}
                solutions.append(row)
        if not solutions or not all(row == solutions[0] for row in solutions):
            raise ValueError("No common incoming counts")
        return solutions[0], len(solutions), rejected

    def hidden(self, reports, source, receiver):
        """Withhold even the new door at the receiving station."""
        if reports[receiver] is not None:
            raise ValueError("Leave the receiver out")
        wanted = self.subtract(self.signatures[source], self.signatures[receiver])
        last = list(reports)
        answers = []
        for door in range(3):
            last[receiver] = door
            observation = self.observe(last)
            if observation[0] == wanted:
                answers.append(self.count(observation, (source,), (receiver,), receiver))
        if len(answers) != 1:
            raise ValueError("Missing or ambiguous reply")
        return answers[0]
