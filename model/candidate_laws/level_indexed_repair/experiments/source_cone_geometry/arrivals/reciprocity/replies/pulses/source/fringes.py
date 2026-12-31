"""Cross-check a measured pair of phases with the clocks on two other paths."""

from collections import Counter
import cmath
from functools import lru_cache
from itertools import islice
import math
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
T = run_path(str(HERE / "pair.py"))
R = T["R"]
Q = 144
FIELDS = ((284, 275), (527, 524), (527, 520), (282, 277))


def windows(books, shared):
    """Match appointments at the two receivers and the two control contacts."""
    route = T["G"]["ROUTES"][1]
    follow, locate = {}, {}
    streams = {pair: [] for pair in FIELDS}
    for i, u in enumerate(route):
        ref = route[i-1 if i else 1]
        for got, paid in islice(R["blocks"](books, u, True), 366):
            assert len(paid) == 3
            if not got:
                continue
            t = got[ref]
            assert t in shared
            if i+1 < len(route):
                follow[t] = paid[route[i+1]]
            for (receiver, payer), bits in streams.items():
                if u == receiver:
                    if payer in got:
                        assert got[payer] in shared
                    bits.append(int(payer not in got))
                    locate[t] = len(bits)
                    assert t[2] == len(bits)
    for k in range(208, 353):
        ticket = (287, 282, k)
        view = {}
        for i, u in enumerate(route):
            for pair, bits in streams.items():
                if u == pair[0]:
                    stop = locate[ticket]
                    assert stop == k+(i+1)//2 and stop-Q+1 > 62
                    view[pair] = tuple(bits[stop-Q:stop])
            if i+1 < len(route):
                ticket = follow[ticket]
        yield tuple(view[p] for p in FIELDS)


def ramp(word):
    """Find an intercept for a floor difference, or certify there is none."""
    n, m = len(word), sum(word)
    x = lo = hi = 0
    for bit in word:
        x += n*bit-m
        lo, hi = min(lo, x), max(hi, x)
    if hi-lo >= n:
        return None
    assert all(bit == ((j+1)*m+hi)//n-(j*m+hi)//n for j, bit in enumerate(word))
    return hi


ROOTS = tuple(cmath.exp(2j*math.pi*i/Q) for i in range(Q))


@lru_cache(maxsize=4096)
def transform(bits, f):
    assert len(bits) == Q
    return sum(ROOTS[-j*f % Q] for j, bit in enumerate(bits) if bit)


@lru_cache(maxsize=512)
def peak(bits):
    (a, f), (b, _) = sorted(((abs(transform(bits, j)), j)
                             for j in range(1, Q//2+1)), reverse=True)[:2]
    assert a-b > 1
    return f


def measure(view, frequencies):
    line = tuple(transform(bits, f) for bits, f in zip(view, frequencies))
    assert len(line) == 4 and all(abs(x) > 1 for x in line)
    return tuple(x/abs(x) for x in line)


def differences(first, later):
    for x, y in zip(first, later):
        phase = y*x.conjugate()
        k = round(Q*cmath.phase(phase)/(2*math.pi)) % Q
        assert abs(phase-ROOTS[k]) < 1e-10
        yield k


def losses(frequencies):
    """Least loss at a wrong whole-ticket delay, and all its minimizers."""
    costs = [sum(1-ROOTS[k*f % Q].real for f in frequencies) for k in range(1, Q)]
    best = min(costs)
    return best, tuple(i for i, x in enumerate(costs, 1) if abs(x-best) < 1e-12)


def check():
    scores = Counter()
    for row in T["load"]():
        blank = None
        for trial in row["trials"]:
            books, shared = R["tickets"]({"contacts": row["roster"]}, trial)
            views = list(windows(books, shared))
            start = views[0]
            assert ramp(start[0]) is not None and ramp(start[1]) is None
            f = peak(start[0]), peak(start[1]), Q//8, Q//3
            assert f == tuple(map(sum, start)) == (55, 21, 18, 48)
            steps = {tuple(j*k % Q for j in f[:2]): k for k in range(Q)}
            assert len(steps) == Q
            base = measure(start, f)
            for gap, view in enumerate(views):
                delta = tuple(differences(base, measure(view, f)))
                estimate = steps[delta[:2]]
                assert delta[2:] == tuple(j*estimate % Q for j in f[2:])
                assert estimate == gap % Q
                scores["repeat" if gap == Q else "correct"] += 1
            assert len(views) == Q+1
            if not trial["extra"]:
                blank = start
                continue
            delta = tuple(differences(measure(blank, f), base))
            apparent = steps[delta[:2]]
            extra = tuple(trial["extra"])
            assert apparent == -T["MENU"][extra] % Q and apparent != 0
            assert delta[2:] == (0, 0)
            consistent = all(j*apparent % Q == 0 for j in f[2:])
            equal = tuple(bits[apparent:]+bits[:apparent] for bits in blank) == start
            assert consistent == equal == (extra == (524, 542))
            scores["alias" if consistent else "caught"] += 1
    return dict(scores)


if __name__ == "__main__":
    if not __debug__:
        sys.exit("Enable assertions.")
    print(check())
    for bins in ((55, 21), (55, 21, 18, 48)):
        print(bins, losses(bins))
