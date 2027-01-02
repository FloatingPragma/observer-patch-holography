"""Retrospective test of X, an independent route through D, and U's silent gap."""

from collections import Counter, defaultdict
from gzip import decompress
from hashlib import sha256
from itertools import pairwise
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE.parent / "read.py"))
B, T, U, C, X, H, J = (R[k] for k in ("BOOK", "T", "U", "C", "X", "H", "J"))
A, CL = T["A"], T["R"]
P, S, K = 65157, 65171, 65158
VIA_X, VIA_D = CL["ROUTES"][:2]
D, Y = VIA_D[2:4]
NINE = "c9f648fea8e8c46733a13154f29194ef32a4cf5fff9bfd63e8f666fec5f2c82f"


def nine():
    raw = decompress((HERE.parents[1] / "probe/nine.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == NINE
    for u, (v, keys, arms) in zip(
        sorted(B["layout"]()[1]), json.loads(raw), strict=True
    ):
        assert u == v and len(arms) == 4
        for arm, page in enumerate(arms):
            yield (u, arm), B["decode"](keys, page)


class Timing:
    """Construct signed paths restricted to recorded predecessors of an endpoint."""

    def __init__(self, chart, cal, panel, books):
        s, g, n, issue = A["ledger"](chart, books, panel, 24)
        self.s, self.g, self.n, self.issue = s, g, n, issue
        self.cal, self.panel = cal, panel
        self.graph = defaultdict(list)
        self.pred = defaultdict(list)
        self.paid = {}
        edges = A["matched"](s, g)
        CL["witness"](edges)
        for (u, v, r), (i, j) in edges.items():
            a, b = (u, i), (v, j)
            self.pred[b].append(a)
            terms = (("h", u, n[a]), ("f", u, v))
            self.paid[u, i, v] = j, terms
            if all(t in cal[0] for t in terms):
                self.graph[a].append((b, terms, ()))
                self.graph[b].append((a, (), terms))
        self.regions = [{U}]
        for _ in range(4):
            last = self.regions[-1]
            self.regions.append(last | {v for u in last for v in chart[u][0]})
        assert self.regions[4] == panel

    def equal(self, terms, n):
        return CL["compare"](self.cal, terms, self.cal[2] * n)

    def span(self, u, i, j, allowed):
        # Take only earlier local entries, matched incoming payments and
        # their predecessors. No later book can supply a path back in time.
        root = (u, j)
        seen = {root}
        work = [root]
        for node in work:
            w, t = node
            for parent in [*self.pred[node], (w, t - 1)]:
                if parent[0] in allowed and parent[1] > 0 and parent not in seen:
                    seen.add(parent)
                    work.append(parent)
        start = (u, i)
        visited = {start}
        todo = [(start, (), ())]
        for a, p, m in todo:
            if a == root:
                candidates = [
                    k
                    for k in (1, 2, 3)
                    if CL["compare"](self.cal, p, m + self.cal[2] * k)
                ]
                return candidates[0] if candidates else None
            for b, plus, minus in self.graph[a]:
                if b in seen and b not in visited:
                    visited.add(b)
                    todo.append((b, p + plus, m + minus))
        return None

    def gaps(self):
        # First try any direct two-payment return, independent of P/S
        # alternation. Otherwise extend the signed search by radius.
        for i in range(1, 22):
            for v in self.regions[1] - {U}:
                if (U, i, v) not in self.paid:
                    continue
                j, left = self.paid[U, i, v]
                if (v, j, U) not in self.paid:
                    continue
                end, right = self.paid[v, j, U]
                if end == i + 1 and self.equal(left + right, 1):
                    yield 1, 1
                    break
            else:
                for radius in range(2, 5):
                    elapsed = self.span(U, i, i + 1, self.regions[radius])
                    if elapsed:
                        yield radius, elapsed
                        break
                else:
                    raise AssertionError("Missing gap certificate")

    def route(self, sequence):
        start = 11
        steps = []
        directions = []
        contacts = []
        waits = []
        for a, b in pairwise(sequence):
            i = next(i for i in range(start, 25) if (a, i, b) in self.issue)
            key = self.issue[a, i, b]
            t, terms = self.paid[a, i, b]
            assert self.g[key] == (t, self.s[key][1])
            if a != U and i != start:
                assert i == start + 1 and self.span(a, start, i, self.panel - {U}) == 1
            steps.append((start, i, t))
            contacts.append(key[2])
            directions.append(terms)
            waits.append(i - start)
            start = t
        # Pair each outgoing passage with the return on that link.
        assert all(self.equal(directions[k] + directions[5 - k], 1) for k in range(3))
        assert start == 11 + sum(waits) + 3
        return tuple(contacts), tuple(waits), steps


def thresholds(chart, q, trial, pair, track):
    """Determine each payment from accumulated credits, with no visit durations."""
    tickets, waits, events = track
    a, b = pair
    d, x, h = int(a == J), int(b == J), int((a, b) == (H, J))
    voters = [chart[X][1][z - 3] for z in R["head"](q[X], 19) if z >= 3]
    assert Counter(voters[:18]) == {C: 6, H: 6, J: 6}
    tc = trial.n

    # At X, a J in position 19 precedes the H reply in both costly cases.
    # C,J share an intake and H,J occupy distinct intakes.
    def mark(p):
        return next(
            t for t in range(1, 25) if sum(len(tc[X, j]) for j in range(1, t + 1)) >= p
        )

    assert (mark(18) == mark(19)) == (pair == (C, J))
    assert tickets == (6 + d, 6 + d, 6 + d, 7 + d, 7 + d + x, 7 + d + x)
    assert waits == (d, 0, 0, h, x, 1)
    # The due credits are predicted by the first door and actual order of
    # intake groups. A receipt enables one issue at these four stations.
    cut = []
    for (u, v), k, (i, j, _) in zip(pairwise(VIA_X), tickets, events, strict=True):
        leading = 0
        for z in q[u]:
            if z >= 3:
                break
            leading += 1
        assert leading == (2 if u == U else 0)
        first = next(z for z in q[u] if z < 3)
        due = (chart[u][0].index(v) - first) % 3 + 1 + 3 * (k - 1) - leading

        def credits(t):
            return sum(len(trial.n[u, r]) for r in range(1, t + 1))

        ready = (first + leading + credits(i - 1)) % 3
        jobs = (chart[u][0].index(v) - ready) % 3 + 1
        assert due == credits(i - 1) + jobs
        assert credits(j - 1) < due <= credits(j)
        cut.append((due, credits(i)))
    assert [r for r, _ in cut] == [
        15 + 3 * d,
        16 + 3 * d,
        18 + 3 * d,
        19 + 3 * d,
        19 + 3 * (d + x),
        21 + 3 * (d + x),
    ]
    assert cut[3][1] == 18 if h else cut[3][1] >= cut[3][0]
    assert cut[4][1] == 21 if x else cut[4][1] >= cut[4][0]
    assert cut[5][0] == cut[5][1] + 1


def independent_echo(trial, i, j):
    # This direct clock uses no station on U-C-X-H or Y.
    terms = []
    path = (D, 65173, 65174, 65173, D)
    for a, b in pairwise(path):
        i, leg = trial.paid[a, i, b]
        terms.append(leg)
    assert i == j
    assert trial.equal(terms[0] + terms[3], 1)
    assert trial.equal(terms[1] + terms[2], 1)


def silent(trial):
    # U's two neighbouring intakes are separated by two P-K echoes.
    for r in (10, 11):
        j = 19 + 2 * (r - 10)
        for u, v, k, m in (
            (P, U, j, r + 9),
            (P, K, j - (r - 10), r + 9),
            (K, P, r + 9, r + 10),
        ):
            assert trial.s[u, v, r][0] == k and trial.g[u, v, r][0] == m
        assert trial.equal(trial.paid[P, r + 9, K][1] + trial.paid[K, r + 9, P][1], 1)
    assert CL["compare"](trial.cal, trial.paid[P, 19, U][1], trial.paid[P, 21, U][1])
    assert trial.span(U, 19, 20, {U, P, K}) == 2


def run():
    cal, chart, at, panel = R["clock"]()
    old = R["trials"]("six")
    trials = dict(nine())
    assert len(trials) == 120 and trials.keys() == old.keys()
    # Lock X's two-payer answer before scoring any routes or gaps.
    frozen = {k: R["forecast"](chart, R["head"](q[X], 19)) for k, q in trials.items()}
    spans = Counter()
    gaps = Counter()
    compare = Counter()
    stops = Counter()
    changes = Counter()
    for k, q in trials.items():
        pair, pred = frozen[k]
        oldpair = R["forecast"](chart, R["head"](old[k][X], 19))[0]
        assert pair == oldpair
        changes[T["trail"](chart, q) != T["trail"](chart, old[k])] += 1
        raw = R["route"](chart, q)
        assert raw[:3] == pred
        assert R["before"](chart, q, 7, 7)
        trial = Timing(chart, cal, panel, q)
        x = trial.route(VIA_X)
        d = trial.route(VIA_D)
        thresholds(chart, q, trial, pair, x)
        assert (x[0], x[2][-1][-1]) == (raw[3], raw[2])
        for w, path in ((X, x), (D, d)):
            _, waits, events = path
            left, right = events[2][1], events[4][1]
            span = trial.span(w, left, right, panel - {U})
            assert span == 1 + waits[3] + waits[4]
            spans[w, right - left, span] += 1
            assert span == (right - left if w == X else max(2, right - left))
            if w == D and right == left + 1:
                independent_echo(trial, left, right)
            assert events[0][1] + span + 2 + (w == X) == events[-1][2]
        diff = x[2][-1][-1] - d[2][-1][-1]
        assert diff == 2 * int(pair == (H, J))
        assert (x[0][-1] == d[0][-1]) == (diff == 0)
        compare[diff] += 1
        gaps.update(trial.gaps())
        p, s = at[2045], at[1941]
        for i in range(1, 22):
            last, next_ = (p, s) if i % 2 else (s, p)
            j = trial.paid.get((U, i, next_), (-1, None))[0]
            if trial.paid.get((next_, j, U), (-1, None))[0] != i + 1 or any(
                set(trial.n[U, m]) & {p, s} != {v}
                for m, v in ((i, last), (i + 1, next_))
            ):
                stops[i - 1] += 1
                break
        else:
            stops[21] += 1
        if k == (64164, 0):
            silent(trial)
    print("Changed trails versus six", changes, "X minus D", compare, flush=True)
    print("Local spans", spans, "alternating clock", stops, "gaps", gaps)
    assert changes == {True: 1, False: 119}
    assert compare == {0: 96, 2: 24} and stops == {21: 96, 19: 16, 17: 8}
    assert spans == {
        (X, 1, 1): 94,
        (X, 2, 2): 2,
        (X, 3, 3): 24,
        (D, 1, 2): 33,
        (D, 2, 2): 85,
        (D, 3, 3): 2,
    }
    assert gaps == {(1, 1): 2485, (2, 1): 20, (3, 1): 5, (2, 2): 10}


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    run()
