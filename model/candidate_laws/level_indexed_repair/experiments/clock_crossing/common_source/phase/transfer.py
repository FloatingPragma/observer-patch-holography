"""Calibrate on return ratios, then hide all six foreign books together."""

from collections import Counter
from fractions import Fraction
from itertools import pairwise
from pathlib import Path
from runpy import run_path


C = run_path(str(Path(__file__).with_name("conversion.py")))
F = C["F"]
REPORTERS = (0, 8, 36, 38, 42, 92)
PANEL = (3, 10, 12, 18, 19, 21, 23, 25, 40, 59, 65, 86, 123, 127, 164)
WIDER = (*PANEL, 94)
EXTRA = {
    "98": ((21, 10), (65, 10), (21, 12), (21, 123), (65, 123), (21, 127),
           (3, 14), (21, 23), (21, 36), (21, 59), (65, 92)),
    "98,7": ((3, 10), (21, 36)),
}
SETUPS = (*EXTRA, "98,98", "98,129", "98,166")


class Prices:
    """Reduce linear readings on directed contacts, retaining exact right sides."""

    def __init__(self):
        self.rows = {}

    def reduce(self, terms):
        work = {e: Fraction(v) for e, v in terms.items() if v}
        total = Fraction()
        for edge, (r, rhs) in self.rows.items():
            factor = work.get(edge, 0)
            if not factor:
                continue
            total += factor * rhs
            for key, x in r.items():
                v = work.get(key, 0) - factor * x
                if v:
                    work[key] = v
                else:
                    work.pop(key, None)
        return work, total

    def add(self, terms, value):
        work, old = self.reduce(terms)
        if not work:
            if old != value:
                raise ValueError("Inconsistent prices")
            return False
        key = min(work)
        n = work[key]
        self.rows[key] = {e: x/n for e, x in work.items()}, (value-old)/n
        return True

    def read(self, terms):
        work, value = self.reduce(terms)
        return None if work else value

    def compare(self, first, second, ratio):
        rule = Counter(second)
        rule.subtract({e: ratio * v for e, v in first.items()})
        return self.add(rule, 0)


class Settings:
    """One local setting change at the selected cut, relative to the opening."""

    def __init__(self, keep):
        self.keep = keep

    def reading(self, panel):
        values = Counter()
        for u in self.keep:
            if u in panel:
                first, last = panel[u]
                values[u, last] += 1
                values[u, (first-1) % 3] -= 1
        return {key: n for key, n in values.items() if n and key[1] != 2}


def project(terms, roster, keep=PANEL):
    """The three outgoing increments at each worker sum to zero."""
    out = {}
    for u in keep:
        a, b, c = roster[u][0]
        out[u, 0] = terms[u, a] - terms[u, b]
        out[u, 1] = terms[u, b] - terms[u, c]
    return out


def runs(root, words, roster, meters=(), keep=PANEL, extended=False):
    path, readings = zip(*F["snapshots"](root, words, roster, (Settings(keep), *meters)), strict=True)
    for u in C["ROLES"]:
        ids = [j for j, v in enumerate(path) if j and v == u]
        assert len(ids) >= 3
        if not extended:
            ids = ids[:3]
        gaps = []
        for x, y in pairwise(ids):
            delta = Counter(readings[y][0])
            delta.subtract(readings[x][0])
            bills = [m.closed(b-a) for m, a, b in
                     zip(meters, readings[x][1:], readings[y][1:], strict=True)]
            gaps.append((delta, bills, Counter(pairwise(path[x:y+1]))))
        yield u, gaps


def calibrate(roster, setups, keep=PANEL):
    graph = {u: n[0] for u, n in roster.items()}
    meters = [F["Grid"](F["Meter"](graph, v), 10) for v in (None, *REPORTERS)]
    tables = [C["calibrate"](v) for v in REPORTERS]
    base = tables[0][0]
    assert all(t[0] == base for t in tables)
    systems = [Prices() for _ in meters]
    span = Prices()
    for g, group in enumerate(C["GROUPS"]):
        terms = Counter(group)
        assert span.add(terms, 0)
        for k, s in enumerate(systems):
            value = base[g] if not k else tables[k-1][1][g]
            assert s.add(project(terms, roster, keep), value)
    for key, pairs in EXTRA.items():
        for u, root in pairs:
            words = setups[key][1][str(root)][0]
            (a, p, _), (b, q, _) = dict(runs(root, words, roster, meters, keep))[u]
            for k, s in enumerate(systems):
                first = p[0] + (p[k] if k else 0)
                second = q[0] + (q[k] if k else 0)
                assert s.compare(a, b, Fraction(second, first))
    assert all(len(s.rows) == 23 for s in systems)
    return systems, span


def predict(systems, settings):
    bills = [s.read(settings) for s in systems]
    if None in bills:
        return None
    return bills[0], tuple(b - bills[0] for b in bills[1:])


def check():
    rotation = F["RACE"] / "rotation"
    roster, setups = F["load"](rotation / "matched.json.gz",
                               "25e3bbf4d0e3856dc0286f52ac0a65e004cb60f5bf0bc05b84366276253e90ea")
    roster = {int(k): v for k, v in roster.items()}
    systems, span = calibrate(roster, setups)
    counts = Counter()
    training = set()
    for key in SETUPS:
        for name, (words, marks) in setups[key][1].items():
            for u, gaps in runs(int(name), words, roster):
                for i, (delta, _, terms) in enumerate(gaps):
                    n, increments = predict(systems, delta)
                    assert n == sum(terms.values())
                    assert increments == tuple(sum(k for (a, b), k in terms.items() if a == h)
                                               for h in REPORTERS)
                    m = marks[str(u)][0]
                    assert increments[1] == max(54, m[i+1]) - max(54, m[i])
                    assert Counter(project(terms, roster)) == delta
                    span.add(terms, 0)
                    training.add(frozenset(terms.items()))
                    counts["matched"] += 1
    assert len(span.rows) == 23
    counts["vectors"] = len(training)

    registrations = F["load"](rotation / "reporters.json.gz",
                              "fca7bac2528abac0a2cac8c47d8d0bce483dfb37506e8625ab8a62245fffe5a5")
    menu = F["load"](rotation / "launches.json.gz",
                     "8a170cc0169558e9b8ac793250f877b07ab849ce2d49ffbf9d254661a43c1534")
    for label, shots in registrations.items():
        contacts = {int(k): v for k, v in menu[label][2].items()}
        assert all(contacts[u] == roster[u] for u in PANEL)
        for name, (base, words, marks) in shots.items():
            root = int(name.split(",")[-1])
            counts["releases"] += 1
            for j, (u, gaps) in enumerate(runs(root, words, contacts)):
                reports = marks[6*j:6*j+6]
                for i, (delta, _, terms) in enumerate(gaps):
                    output = predict(systems, delta)
                    free = span.read(terms) is None
                    counts["outside"] += int(free)
                    counts["new"] += int(frozenset(terms.items()) not in training)
                    if output is None:
                        assert free
                        counts["abstain"] += 1
                        continue
                    steps, advances = output
                    observed = tuple(max(m[i+1], b)-max(m[i], b)
                                     for m, b in zip(reports, base, strict=True))
                    counts["wrong length"] += int(steps != sum(terms.values()))
                    counts["wrong credits"] += sum(a != b for a, b in
                                                   zip(advances, observed, strict=True))
                    counts["comparisons"] += 6
                    counts["positive"] += sum(x > 0 for x in observed)
                    if not free:
                        assert advances == observed and steps == sum(terms.values())
    return dict(counts)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(check())
