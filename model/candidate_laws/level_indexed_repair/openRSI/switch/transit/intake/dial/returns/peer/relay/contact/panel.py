"""Smallest common sets of books for the four longest payment chains."""

from collections import Counter
from functools import lru_cache
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
W = run_path(str(HERE / "window.py"))
R = W["R"]
T = R["T"]
P = R["P"]
CORE = frozenset((71, 96, 100, 131, 135, 143, 168, 170, 174, 215))
CHOICES = {CORE | {69}, CORE | {213}}
PANEL = CORE | {69}


def trim(families):
    # Only panels of size at most eleven can improve on our witness.
    out = []
    for s in sorted({s for s in families if len(s) <= 11}, key=len):
        if not any(a <= s for a in out):
            out.append(s)
    return tuple(out)


def compare(w, u, peer, stops, area=None):
    """Keep all minimal supports tied at the maximum, or just use one panel."""

    @lru_cache(None)
    def ix(x, inc, y):
        return tuple(j for j, z in enumerate(w[x]) if z == (inc, y))

    lo, mid, hi = (ix(u, 1, peer)[a - 1] for a in stops)
    blank = (-1, ())
    start = (0, (frozenset({u}),))

    def extend(pair, prev, x):
        a, sa = pair
        b, sb = prev
        if b < 0 or b + 1 < a:
            return pair
        if area is not None:
            return b + 1, ()
        plus = tuple(f | {x} for f in sb)
        return b + 1, trim(plus + (sa if a == b + 1 else ()))

    @lru_cache(None)
    def at(x, i):
        if i < 0 or (x == u and i < lo):
            return blank, blank
        if x == u and i == lo:
            return start, blank
        a, b = at(x, i - 1)
        inc, y = w[x][i]
        if inc and (area is None or y in area):
            j = ix(y, 0, x)[ix(x, 1, y).index(i)]
            p, q = at(y, j)
            a, b = extend(a, p, x), extend(b, q, x)
        return a, (start if x == u and i == mid else b)

    total, later = at(u, hi)
    early = at(u, mid)[0]
    at.cache_clear()
    ix.cache_clear()
    return early, later, total


def support(w, target, prior):
    for u, v, stops in [(131, 170, (1, 2, 6)), (170, 135, (2, 3, 8))]:
        first, last, both = compare(w, u, v, stops)
        assert (first[0], last[0], both[0]) == target
        for _, options in (first, last):
            prior = trim(f | g for f in prior for g in options)
    return prior


def local(w, target, area):
    for u, v, stops in [(131, 170, (1, 2, 6)), (170, 135, (2, 3, 8))]:
        assert tuple(n for n, _ in compare(w, u, v, stops, area)) == target


def timing(w, r, marks, target):
    start = {u: r["start"][str(u)][0] for u in PANEL}
    graph = T["F"]["D"]["boundary"](w, start, {})[0]
    edges = [(s, t) for s, targets in graph.items() for t in sorted(targets)]
    p = T["P"]
    basis = {}
    paths, roots = p["CLOSE"]["forest"](edges, basis)
    unit = {(131, 170): 1, (170, 131): 1}
    for u, values in zip((170, 131), zip(*marks)):
        for i, j, n in zip(values, values[1:], target[:2]):
            x, y = (u, i), (u, j)
            assert roots[x] == roots[y]
            interval = p["add"](paths[y], paths[x], -1)
            assert n % 2 == 0 and not p["reduce_row"](
                p["add"](interval, unit, -(n // 2)), basis
            )
    return edges


RATES = {
    "AcBbABa": 1,
    "AcBbABac": 1,
    "AcBbABacCbA": 1,
    "AcBbABacCbAB": 1,
    "AcBbABacCbABa": 6,
    "aAcAbBaABcbCaAc": 4,
    "aAcABbaAcBCbaAc": 4,
}


def revised(text):
    key = "".join(text[j - 1] for j in (17, 20, 27, 31))
    if key in ("BBBA", "BBcA", "bBBA", "bcBA"):
        return 4, 26
    if key in ("AccB", "bccA", "bccB"):
        return 6, 24
    return 6, 26


def counter(text):
    # Work in half units. Short keys match only the beginning of a purchase.
    total = 0
    dates = []
    for j, symbol in enumerate(text, 1):
        word = text[max(0, j - 15) : j]
        total += RATES.get(word, 2 * W["PRICES"].get(word, 1))
        if symbol == "B":
            dates.append(total)
            if len(dates) == 8:
                break
    return dates[2] - dates[1], dates[7] - dates[2]


def check_local(w, target):
    text = W["letters"](w[170])
    stops, _ = W["intervals"](text)
    assert stops[2] > 31
    assert revised(text) == target[:2]
    assert counter(text) == tuple(2 * n for n in target[:2])


def previous():
    counts = Counter()
    for size in (8, 9, 6, 7, 2, 3, 5, 4):
        for key, w, r, _ in W["books"](size):
            n = 24 if any(R["PATHS"]["flags"](w[170])) else 26
            target = 6, n, 6 + n
            check_local(w, target)
            for area in CHOICES:
                local(w, target, area)
            timing(w, r, P["read"](w, r), target)
            counts[n] += 1
        print(size, counts, flush=True)
    assert counts == {24: 192, 26: 2712}


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    previous()
