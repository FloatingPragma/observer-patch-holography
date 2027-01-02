"""Check a local midpoint using signed passages in the passive release archive."""

from collections import Counter
from itertools import groupby, pairwise
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE / "passive.py"))
NAMES = "UPSCDAB"
LOW = (2034, 2045, 1941, 2039, 2032, 1937, 1942)
HIGH = (65180, 65157, 65171, 65183, 65178, 65173, 65174)
SWITCHES = (1, 12, 54, 71, 84)
TRANSIENTS = (2, 14)
CONSTANTS = (0, 5)


def contacts(chart, books, sites, count):
    """Intakes are numbered locally. A burst before any intake has index zero."""
    by_site = dict(zip(sites, NAMES, strict=True))
    issues, arrivals = {}, {}
    for u, name in by_site.items():
        sent, got = Counter(), Counter()
        intake = 0
        for incoming, ops in groupby(books[u], lambda x: x % 8 >= 3):
            intake += incoming
            if intake > count - (name == "D"):
                break
            word = list(ops)
            ports = [q % 8 - 3 * incoming for q in word]
            assert len(ports) == len(set(ports)) and set(ports) <= {0, 1, 2}
            if incoming:
                assert ports == sorted(ports)
            for port, q in zip(ports, word, strict=True):
                peer = chart[u][int(incoming)][port]
                if peer not in by_site:
                    continue
                other = by_site[peer]
                if incoming:
                    got[other] += 1
                    arrivals[other, name, got[other]] = intake, q // 8
                else:
                    sent[other] += 1
                    issues[name, other, sent[other]] = intake, q // 8
        assert intake > count - (name == "D")
    marks, edges = {}, {}
    for key, (j, payload) in arrivals.items():
        x, y, n = key
        i, sent = issues[key]
        assert payload == sent
        assert (x, i, y) not in edges
        edges[x, i, y] = j
        if y == "U":
            marks[x, n] = j
    return marks, edges


def follow(edges, path, start):
    for x, y in pairwise(path):
        start = edges[x, start, y]
    return start


def witness(edges, shift=False):
    """An independent positive duration assignment for all seven-site links."""
    def date(x, i):
        return 4 * i - 2 * (x in "PSCA") - int(shift and x == "U" and i % 2 == 0)

    for (x, i, y), j in edges.items():
        if i == 0:
            continue
        elapsed = date(y, j) - date(x, i)
        delta = {"SU": -1, "UP": 1}.get(x + y, 0) if shift else 0
        if elapsed != 2 + delta:
            return False
    return True


def certify(marks, edges, first, middle, last):
    """Check the four comparisons separately, within one and the same history."""
    p = marks["P", first]
    d = 2 * first - 1
    assert follow(edges, "UCU", p) == marks["S", first]
    assert follow(edges, "DC", d) == follow(edges, "UC", p)
    assert follow(edges, "DAB", d) == follow(edges, "USB", p)
    assert follow(edges, "UCDCU", marks["P", middle]) == marks["P", middle + 1]
    c = 2 * last - 1
    assert follow(edges, "CU", c) == marks["P", last]
    assert follow(edges, "CDAB", c) == follow(edges, "CUSB", c)


def algebra():
    """Cancel the unknown directed passages without estimating any one of them."""
    def terms(*paths):
        return Counter(x + y for path in paths for x, y in pairwise(path))

    def diff(a, b):
        result = a.copy()
        result.subtract(b)
        return result

    # Signed sums, including negative coefficients.
    residual = diff(terms("UCU"), terms("USU"))
    residual.update(residual.copy())
    residual.subtract(diff(terms("DAB", "UC"), terms("USB", "DC")))
    residual.update(diff(terms("CDAB"), terms("CUSB")))
    residual.subtract(diff(terms("UCDCU"), terms("USUPU")))
    assert residual == diff(terms("UPU"), terms("USU"))


def inspect(level, index, marks, edges):
    high = level == 202
    middle, last = (14, 22) if high else (8, 13)
    assert witness(edges)
    for k in range(1, last + 1):
        p, s = marks["P", k], marks["S", k]
        assert (p, s) == (2 * k - 1, 2 * k)
        assert follow(edges, "USU", p) == s
        if k < last:
            assert follow(edges, "UPU", s) == marks["P", k + 1]

    hits = {j for (x, _), j in marks.items() if x == "C"}
    word = "".join(str(int(j in hits)) for j in range(1, 2 * last + 1))
    if index in CONSTANTS:
        assert word == "10" * last and witness(edges, shift=True)
        return word

    first = 1 if index in TRANSIENTS else 5 if index in (1, 12) else 6
    certify(marks, edges, first, middle, last)
    assert not witness(edges, shift=True)

    if index in TRANSIENTS:
        assert word[:6] == "110101"
    else:
        phase = "1100" if first == 5 else "0011"
        expected = (phase * last)[:len(word)]
        # Locate the first failure without censoring the later marks.
        length = next(i for i, b in enumerate(word) if b != expected[i])
        assert length == {202: {5: 25, 6: 23}, 5: {5: 13, 6: 15}}[level][first]
        centered = [2 * int(bit) - 1 for bit in word]
        assert all(centered[i] == -centered[i + 2] for i in range(length - 2))
        assert centered[length] == centered[length - 2]
    assert word[2 * (middle - 1):2 * (last - 1)] == "10" * (last - middle)
    return word


def summary():
    algebra()
    data = LAB["load"]()
    output = {}
    for key in ("202/0", "202/1", "5/0"):
        level = int(key.split("/")[0])
        sites = HIGH if level == 202 else LOW
        last = 22 if level == 202 else 13
        layouts = [LAB["layout"](level, flip) for flip in (0, 1)]
        trials = [LAB["trials"](data[f"{key}/{flip}"]) for flip in (0, 1)]
        output[key] = panel = {}
        for i, pair in enumerate(zip(*trials, strict=True)):
            if i not in SWITCHES + TRANSIENTS + CONSTANTS:
                continue
            assert all(LAB["reverse_intakes"](pair[0][u]) == pair[1][u] for u in sites)
            matched = []
            for (chart, at), books in zip(layouts, pair, strict=True):
                assert tuple(at[u] for u in LOW) == sites
                matched.append(contacts(chart, books, sites, 2 * last))
            assert matched[0] == matched[1]
            panel[i] = inspect(level, i, *matched[0])
        assert set(panel) == set(SWITCHES + TRANSIENTS + CONSTANTS)
    return output


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    for placement, results in summary().items():
        print(placement, results)
