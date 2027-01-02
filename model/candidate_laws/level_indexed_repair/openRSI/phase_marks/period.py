"""Passive sampling and a withheld P16 on U's signed records."""

from collections import Counter
from fractions import Fraction as Q
from itertools import groupby, combinations
from pathlib import Path
from runpy import run_path

E = run_path(str(Path(__file__).with_name("energy.py")))
C = E["C"]
OUTER = C["OUTER"]
CLOCK = OUTER["CLK"]


def period(word):
    return next(d for d in range(1, len(word)+1) if word[d:] == word[:-d])


def different(a, i, b, j):
    """Start at i and j. Compare any common shift, including negative shifts."""
    return any(x != b[t+j-i] for t, x in enumerate(a) if 0 <= t+j-i < len(b))


def packing(active, quiet, slots):
    """At each quiet slot reserve one or two orthogonal dimensions."""
    assert all(different(a, i, b, j) for (a, i), (b, j) in combinations(active, 2))
    assert all(different(a, i, quiet, h) for a, i in active for h in slots)
    assert all(different(quiet, h, quiet, k) for h, k in combinations(slots, 2))


def rotate(w, d):
    return w[d:]+w[:d]


def margins():
    # Dimension bound for a single word with errors.
    assert Q(11)/(1+40*Q(3, 320)) == 8
    # Normalized mean energies of the Fourier ladders in units pi*alpha/T.
    for p in range(1, 27):
        for step in (Q(1), Q(1, 2)):
            spectrum = [2*j/(step*p) for j in range(p)]
            assert sum(spectrum)/p == (1-Q(1, p))/step
            assert max(spectrum) == 2*(1-Q(1, p))/step
            assert sum(x+1/(step*p) for x in spectrum)/p == 1/step
    # Nine-cycle plus quiet level. The 2 by 2 block has eigenvalues 0,6.
    other = [2+Q(2*j, 9) for j in range(1, 9)]
    assert (3+sum(other))/9 == 3
    assert 3-Q(3, 3) == 2


def fitted_words(a, b, level):
    """Witnesses fixed before testing the additional 54 bit."""
    assert (a, b) == (
        ("1100110011001100101010", "0011001100110010101010") if level == 202
        else ("11001010101010", "00110010101010")
    )
    x, y = a[::2], b[::2]
    if level == 5:
        assert (period(x), period(y), period(a), period(b)) == (6, 7, 14, 13)
        return
    assert (period(x), period(y), period(a), period(b)) == (10, 11, 22, 21)
    assert rotate(x, 1) == y
    # Two consecutive quiet slots each exhaust the same complement.
    packing([(y, j) for j in range(11)], "1"*11, [4])
    packing([(y, j) for j in range(11)], "1"*11, [5])
    assert y[0] == "0"  # P-only minimum at P16
    # At half-period sampling the only possible overlaps at the withheld
    # index have reading 1. The two quiet slots have opposite readings.
    active = [(a, j) for j in range(22)]+[(b, 20), (b, 21)]
    quiet = "10"*11
    packing(active, quiet, [8, 9])
    packing(active, quiet, [9, 10])
    assert [(w, j) for w, j in active if not different(w, j, b, 22)] == [(a, 0)]
    assert a[:2] == "11"
    basis = active+[(quiet, 8), (quiet, 9)]
    assert {w[j] for w, j in basis if not different(w, j, b, 22)} == {"1"}
    assert rotate(a+"10", 2)[:len(b)] == b


def longer(a, b, level):
    x, y = a[::2], b[::2]
    if level == 202:
        # Append only the reserved opening 54 pair.
        assert b[-2:] == "10"
        assert period(y) == 12
        assert rotate(x+"1", 1) == y
        packing([(y, j) for j in range(12)], "1"*11, [5])
        packing([(a, j) for j in range(22)]+[(b, j) for j in range(20, 24)],
                "10"*11, [10, 11])
        assert rotate(a+"1010", 2)[:len(b)] == b
        # Continue only the P clock to the last repeating exterior passage.
        full_a, full_b = x+"1"*6, y+"1"*5
        assert rotate(full_a, 1) == full_b
        assert (period(full_a), period(full_b)) == (16, 17)
        packing([(full_b, j) for j in range(17)], "1"*12, [10])
    else:
        active = [(x, j) for j in range(1, 7)]+[(y, 0), (y, 1)]
        packing(active, "1"*6, [5])
        assert rotate(x+"0", 7)[:7] == y
        packing([(a, j) for j in range(13)]+[(b, 0), (b, 1)], "10"*6, [9, 10])
        assert rotate(a+"0", 13)[:len(b)] == b
        x, y = x+"1", y+"1"
        active = [(x, j) for j in range(1, 8)]+[(y, 0), (y, 1)]
        packing(active, "1"*8, [6])
        assert rotate(x+"0", 8)[:8] == y and x[2:8] == "1"*6


def chain(chart, books, path, start, limit):
    events = {}
    for a in {edge[0] for edge in path}:
        events.update(CLOCK["passages"](a, chart, books[a], limit+1))

    def key(k):
        return CLOCK["key"](CLOCK["walk"](events, path, k), 2)

    first = key(start)
    for k in range(start+1, limit+1):
        try:
            if key(k) != first:
                return k
        except KeyError:
            return k
    return limit+1


def offset_control(direct, chart, role, at, rev, pr, case, release):
    """Compare the occupied projection with the larger direct archive."""
    names = C["address"](202, 0)[1]
    move = {x: at[key] for key, x in names.items()}
    words = direct[f"202/{int(rev)}/{pr}"]
    named = next(w for j, w in enumerate(C["P"]["trials"](words)) if j == case)
    w = {j: r.translate(C["P"]["STRIP"]) for j, r in named.items()}
    assert all(w[k] == release[k] for k in role)
    # From 65157 to 65180 and from 65171 to 65180, by signed passages.
    path = [(65157, 65180, 0), (64130, 65157, 0), (65157, 65158, 0),
            (65158, 65157, 0), (65157, 64130, 0), (64130, 64153, 1),
            (64153, 64130, 1), (64158, 64153, 1), (64155, 64158, 0),
            (64138, 64155, 0), (64143, 64138, 0), (64136, 64143, 0),
            (65169, 64136, -1), (64136, 65169, 0), (65169, 65174, 0),
            (65174, 65171, 0), (65171, 65180, 0)]
    edges = [(move[x], move[y], n) for x, y, n in path]
    assert chain(chart, w, edges, 5, 16) == 12


def check():
    margins()
    direct = C["P"]["load"]()
    panels, intervals = {}, {}
    totals = Counter()
    for level, rev, pr, case, arms in C["archive"](False):
        at = C["address"](level, pr)[1]
        chart, roles = C["panel"](level, pr)
        u, c, _, _, _, _, _, p = roles[:8]
        group = 0 if case in (1, 12) else 1 if case in (54, 71, 84) else 2
        panel = panels.setdefault((level, rev, pr), {})
        for paid, (pre, bid, offer, end, _, _) in enumerate(arms):
            before = C["pages"](roles, pre)
            test = C["after"](roles, before, offer)
            assert bid == 2-paid and C["issues"](test[roles[5]]) == 1
            if not paid:
                blank = test
            else:
                assert test == blank
            w = C["after"](roles, before, end)
            C["check_books"](chart, w)
            first = CLOCK["key"](OUTER["traces"](chart, at, w)[5], 2)
            assert intervals.setdefault((level, rev, pr), first) == first
            stop = chain(chart, w, OUTER["route"](at), 5, 22)
            if paid:
                assert stop == (21 if level == 202 else 12)
            else:
                assert stop == (15 if level == 202 else 9)+(group == 1)
            count = 15 if level == 202 else 11
            full = C["marks"](chart, roles, w, count)[0][8:]
            p_only = []
            for incoming, block in groupby(w[u], lambda v: v >= 3):
                if incoming:
                    payers = [chart[u][1][v-3] for v in block]
                    if p in payers:
                        p_only.append(str(int(c in payers)))
            assert len(p_only) > stop
            word = "".join(p_only[4:stop])
            assert word.startswith(full[::2][:len(word)])
            if not paid or group == 2:
                assert word == "1"*(stop-4)
                take = min(stop, count)-4
                assert full[:2*take] == "10"*take
            if paid:
                assert panel.setdefault(group, full) == full
                assert word == full[::2]+"1"*(stop-count)
                if level == 202 and case == 54:
                    offset_control(direct, chart, roles, at, rev, pr, case, w)
                    panel[3] = C["marks"](chart, roles, w, 16)[0][30:32]
            totals[level, paid, stop] += 1
    assert len(panels) == 6
    for (level, _, _), panel in panels.items():
        a, b = panel[0], panel[1]
        fitted_words(a, b, level)
        longer(a, b+panel.get(3, ""), level)
    print("P16 S16 on 54:", [p[3] for p in panels.values() if 3 in p])
    print("Matched P cuts:", dict(totals))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
