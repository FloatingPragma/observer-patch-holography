"""Direct counts and directed paths in the unprobed books, after both price cuts."""

from bisect import bisect_left
from collections import Counter, defaultdict
from itertools import groupby, product
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
B = run_path(str(HERE.parent / "check.py"))
M, P = B["M"], B["P"]
U, C, X, D, V, H, Y = (B[w] for w in "UCXDVHY")
OUT = {H: 64786, Y: 65252}
NEXT = {H: X, Y: V}
ROUTES = {
    H: ((U, C, X, H), (C, X, H), (X, H), (V, H), (D, C, X, H), (D, Y, V, H)),
    Y: ((U, C, D, Y), (C, D, Y), (D, Y), (V, Y), (X, C, D, Y)),
}


class Links:
    def __init__(self, chart, pages):
        self.chart, self.pages = chart, pages
        self.pos = {}

    def indices(self, w, code):
        key = w, code
        if key not in self.pos:
            self.pos[key] = [i for i, z in enumerate(self.pages[w]) if z % 8 == code]
        return self.pos[key]

    def match(self, a, b, n):
        """n is a zero-based ordinal on the directed contact."""
        i = self.indices(a, self.chart[a][0].index(b))[n]
        j = self.indices(b, 3 + self.chart[b][1].index(a))[n]
        assert self.pages[a][i] // 8 == self.pages[b][j] // 8
        return i, j

    def follow(self, route, start):
        for a, b in zip(route, route[1:]):
            n = bisect_left(self.indices(a, self.chart[a][0].index(b)), start)
            i, j = self.match(a, b, n)
            assert i >= start
            start = j + 1
        return start

    def jobs(self, w):
        """Count local jobs and verify every payment on the marked intakes."""
        outside = OUT[w]
        groups = [
            (inc, list(g))
            for inc, g in groupby(enumerate(self.pages[w]), lambda p: p[1] % 8 >= 3)
        ]
        by_number = {}
        for k, (inc, group) in enumerate(groups):
            if not inc:
                continue
            senders = [self.chart[w][1][z % 8 - 3] for _, z in group]
            if outside not in senders:
                continue
            n = len(by_number) + 1
            assert senders.count(outside) == 1
            if n >= 8:
                assert groups[k + 1][0] is False
                issues = groups[k + 1][1]
                for i, z in group + issues:
                    code = z % 8
                    ordinal = bisect_left(self.indices(w, code), i)
                    if code >= 3:
                        a = self.chart[w][1][code - 3]
                        assert self.match(a, w, ordinal)[1] == i
                    else:
                        b = self.chart[w][0][code]
                        assert self.match(w, b, ordinal)[0] == i
                assert len(issues) == len(group)
                by_number[n] = (
                    len(issues),
                    int(NEXT[w] in senders),
                    group[0][0],
                    issues[-1][0] + 1,
                )
            else:
                by_number[n] = None
            if n == 12:
                break
        return by_number


def passive():
    raw = P["load"]()
    rows = B["load"](HERE.parent / "turns.json.gz", B["DIGEST"])
    assert [tuple(r[:3]) for r in rows] == list(
        product((False, True), (False, True), range(96))
    )
    for rev, priority in product((False, True), repeat=2):
        chart = P["layout"](202, priority)[0]
        trials = list(P["trials"](raw[f"202/{int(rev)}/{int(priority)}"]))
        paths, errors, signals = Counter(), Counter(), Counter()
        joint = defaultdict(set)
        for a, b, i, stops in rows:
            if (a, b) != (rev, priority):
                continue
            m5, m6 = (sum(t[2][0]) for t in stops)
            delta = m5 - m6
            signals[delta] += 1
            free = trials[i]
            lengths = dict(zip(sorted(free), stops[1][0], strict=True))
            trace = Links(chart, free)
            if i in (0, 66):
                assert (m5, m6) == ((6, 6) if i == 0 else (5, 5))
            observed = []
            for w in (H, Y):
                marks = trace.jobs(w)
                jobs, companions, at, end = zip(*(marks[j] for j in range(8, 13)))
                if i == 66:
                    assert end[2] <= 182
                    assert free[w][:182].translate(P["STRIP"]) == trials[0][w][
                        :182
                    ].translate(P["STRIP"])
                ok = [trace.follow(r, lengths[r[0]]) <= at[0] for r in ROUTES[w]]
                if w == H:
                    paths[tuple(ok[-2:])] += 1
                    assert all(ok[:-2]) and any(ok[-2:])
                else:
                    assert all(ok)
                for q in (jobs, companions):
                    assert q[0] - q[1] == q[2] - q[1] == delta
                for j in (2, 3):
                    errors[w, j] += jobs[j] - jobs[j + 1] != (-1) ** j * delta
                observed.append(jobs[:3])
            joint[tuple(observed)].add((m5, m6))
        assert signals == {0: 91, -1: 3, 1: 2}
        assert paths == {(True, True): 80, (False, True): 9, (True, False): 7}
        assert errors == {(H, 2): 0, (H, 3): 6, (Y, 2): 69, (Y, 3): 19}
        assert joint[((2, 1, 2), (2, 1, 2))] == {(6, 5)}
        assert joint[((1, 2, 1), (1, 2, 1))] == {(5, 6)}
        assert sum(s == {(6, 6), (5, 5)} for s in joint.values()) == 4
        print(
            int(rev),
            int(priority),
            signals,
            paths,
            errors,
            "shared",
            sum(len(v) > 1 for v in joint.values()),
        )


def launched():
    """Same opening, different trigger. These prices follow by balance."""
    sale = M["SALE"]
    rows = sale["read"](sale["FILE"], sale["DIGEST"])
    amounts = B["load"](B["LAB"] / "aliases.json.gz", B["OPENINGS"])[3][0]
    joint = M["LOOPS"]
    extra = {
        (lv, rev, pr, plan): words
        for lv, rev, pr, plan, words in B["load"](joint["FILE"], joint["DIGEST"])
    }
    old = joint["T"]["archive"](2) | joint["T"]["archive"](3)
    totals = Counter()
    for lv, rev, pr, plan, cuts, words in rows:
        if lv != 202 or pr == 2:
            continue
        key = lv, rev, pr, plan
        chart, roles = sale["layout"](lv, pr)
        free = {int(w): bytes.fromhex(s) for w, s in (old[key][2] | extra[key]).items()}
        assert all(free[w].hex() == s for w, s in zip(roles, words, strict=True))
        trace = Links(chart, free)
        bills = []
        for _, pos, *_ in cuts[:2]:
            lengths = dict(zip(roles, pos, strict=True))
            start = dict(zip((U, X, V, D), amounts, strict=True))
            x, c, d, v = (
                start.get(w, 0) + lengths[w] - 2 * sale["issues"](free[w][: lengths[w]])
                for w in (X, C, D, V)
            )
            assert 0 <= x <= 3 and c == 0 and 0 <= d <= 2 and 0 <= v <= 1
            bills.append(10 - x - d - v)
        m5, m6 = bills
        for w in (H, Y):
            marks = trace.jobs(w)
            jobs = [marks[k][0] for k in (8, 9, 10)]
            assert jobs == (
                [7 - m6, 7 - m5, 7 - m6] if w == H else [m5 - 4, m6 - 4, m5 - 4]
            )
            assert trace.follow(ROUTES[w][0], lengths[U]) <= marks[8][2]
        totals[m5, m6] += 1
    assert totals == {(6, 6): 12, (5, 6): 12, (6, 5): 12, (5, 5): 12}
    print("Launched", totals)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    passive()
    launched()
