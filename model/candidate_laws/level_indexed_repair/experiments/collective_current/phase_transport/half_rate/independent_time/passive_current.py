"""Seven oriented circulations compared on three observers' local receipt records."""

from collections import Counter, defaultdict
from fractions import Fraction as Q
from functools import cache
from pathlib import Path
from runpy import run_path
import sys

P = run_path(str(Path(__file__).resolve().with_name("passive.py")))
# Central circuit and its six neighbouring faces. Shared edges run opposite ways.
FACES = (
    (65183, 65176, 65165, 65166, 65163, 65178),
    (65180, 65157, 65158, 65155, 65176, 65183),
    (65155, 64772, 64797, 64786, 65165, 65176),
    (64786, 64791, 64784, 65161, 65166, 65165),
    (65161, 65248, 65255, 65252, 65163, 65166),
    (65252, 65277, 65266, 65173, 65178, 65163),
    (65173, 65174, 65171, 65180, 65183, 65178),
)
READERS = ((65180, 65157), (65248, 65161), (65157, 65180))
SHAPES = (
    (0, 1, 0, 0, 0, -1, -1),
    (1, 0, 1, -1, 0, 0, 1),
    (0, -2, -1, 0, 0, -1, 1),
)


def signs():
    out = defaultdict(list)
    for i, r in enumerate(FACES):
        for u, v in zip(r, r[1:] + r[:1]):
            out[u, v].append((i, 1))
            out[v, u].append((i, -1))
    assert len(out) == 60
    return out


WEIGHT = signs()
PANEL = set().union(*FACES)
assert len(PANEL) == 24


def currents(chart, books):
    words = {u: w.translate(P["STRIP"]) for u, w in books.items()}
    # At 65157 use only the two payload bits on receipts 2 and 3 from 65180.
    (a, b), stop = P["observe"](books[65157], chart[65157][1].index(65180), 2)
    answer = a - b
    # Independent answer at 65248 with the original reversed convention.
    (c, d), _ = P["observe"](books[65248], chart[65248][1].index(65161), 0)
    assert c - d == answer
    bare = []

    @cache
    def sent(u, v, n):
        start = sent(u, v, n - 1) + 1 if n > 1 else 0
        return words[u].index(chart[u][0].index(v), start)

    def one(reader, payer):
        pos = Counter()
        total = [0] * 7
        last = total.copy()

        def trace(u, end):
            # Add each entry exactly once to this reader's growing signed past.
            w = words[u]
            for j in range(pos[u], end + 1):
                x = w[j]
                if x < 3:
                    for i, d in WEIGHT.get((u, chart[u][0][x]), ()):
                        total[i] += d
                else:
                    v = chart[u][1][x - 3]
                    if v in words:
                        t = sent(v, u, w.count(x, 0, j + 1))
                        assert books[v][t] // 8 == books[u][j] // 8
                        trace(v, t)
                pos[u] += 1

        w = words[reader]
        slot = chart[reader][1].index(payer) + 3
        end, seen, result = -1, None, []
        for k in range(1, 13):
            end = w.index(slot, end + 1)
            while w[end + 1] >= 3:
                end += 1
                assert w[end] != slot
            trace(reader, end)
            if reader == 65248:
                bare.append(w[: end + 1])
            if seen is None and pos[65157] > stop:
                seen = k
            if k >= 5:
                result.append(tuple(x - y for x, y in zip(total, last)))
            last = total.copy()
        return result, seen

    values = [one(u, v) for u, v in READERS]
    sent.cache_clear()
    return answer, tuple(v[0] for v in values), tuple(v[1] for v in values), bare


def moments(words):
    """Give equal weight to the two observed starting positions on each opening."""
    assert len(words) == 96
    assert sum(w[0] for w in words) == -1 and sum(w[1] for w in words) == 1
    sample = [w[t : t + 5] for w in words for t in (0, 1)]
    assert Counter(sample) == Counter(w[::-1] for w in sample)
    assert Counter(sample) == Counter(w[t : t + 5] for w in words for t in (1, 2))
    assert Counter(w[0] for w in sample) == {0: 182, 1: 5, -1: 5}
    r = Q(5, 96)
    for power in (1, 2):

        def mean(xs):
            return Q(sum(xs), len(sample))

        m = mean(w[0] ** power for w in sample)
        c = [mean((w[0] * w[j]) ** power for w in sample) for j in range(5)]
        # Determinant of the link reflection matrix for 1 and x**power.
        assert c[1] - m * m == (-r if power == 1 else r * (1 - r))
        assert c[0] * c[2] - c[1] ** 2 == 0
        # Fit the first two moments, reserve lags 2 through 4.
        ratio = c[1] / c[0]
        assert c[2:] == [c[0] * ratio**j for j in range(2, 5)]
        if power == 1:
            assert all(c[j + 2] + 2 * c[j + 1] + c[j] == 0 for j in range(3))
        else:
            assert c == [r] * 5


def check():
    raw = P["load"]()
    reference = P["layout"](202, False)[1]
    enrolled = set(reference.values()) if "--wide" in sys.argv else PANEL
    for name, panel in sorted(raw.items()):
        level, _, flip = map(int, name.split("/"))
        sites, at = P["layout"](level, flip)
        address = {v: at[u] for u, v in reference.items() if v in enrolled}
        back = {u: v for v, u in address.items()}
        chart = {
            v: tuple(tuple(back.get(n) for n in line) for line in sites[u])
            for v, u in address.items()
        }
        assert all(v in chart[u][0] for u, v in WEIGHT)
        unseen, errors, words = Counter(), Counter(), []
        prefixes = [set() for _ in range(12)]
        for books in P["trials"](panel):
            x, streams, reached, bare = currents(
                chart, {v: books[u] for v, u in address.items()}
            )
            for group, prefix in zip(prefixes, bare, strict=True):
                group.add(prefix)
            unseen[reached] += 1
            words.append(tuple(j[1] for j in streams[0][:7]))
            for k, block in enumerate(zip(*streams, strict=True), 4):
                for i, (vec, shape) in enumerate(zip(block, SHAPES, strict=True)):
                    if vec != tuple(x * (-1) ** k * h for h in shape):
                        errors[k, i] += 1
        assert unseen == {(3, 5, 3): 77, (3, 6, 3): 19}
        end = 11 if level == 202 else 6
        assert all(len(ps) == 1 for ps in prefixes[:end])
        assert len(prefixes[end]) == 2
        if level == 202:
            assert errors == {(11, 0): 28, (11, 1): 73}
            moments(words)
        else:
            assert {k: v for k, v in errors.items() if k[0] <= 6} == {
                (6, 0): 27,
                (6, 1): 73,
            }
        print(name, "first failing interval", min(k for k, i in errors))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
