"""Trace both legs and date Y's pilot report from O's own complete book."""

from fractions import Fraction as Q
from graphlib import TopologicalSorter
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
CLOCK = run_path(str(HERE.parents[1] / "clock.py"))
ECHO = CLOCK["ECHO"]


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def prefix(graph, cuts):
    stack = [(h, n) for h, n in cuts.items() if n]
    found = {}
    while stack:
        v = stack.pop()
        if v in found:
            continue
        found[v] = set(graph[v])
        stack.extend(graph[v])
    assert all(v[1] <= cuts[v[0]] for v in found if v[0] in cuts)
    return found


def append_report(graph, cut, reports, y, roster):
    graph = graph.copy()
    new = {int(u): bytes.fromhex(w) for u, w in reports.items()}
    ys = new[y]
    neighbours = set(roster[str(y)]["doors"])
    assert set(new) - {y} == neighbours
    assert len(ys) <= 3 and all(w // 8 == 31 and w % 8 < 3 for w in ys)
    paid = []
    for i, word in enumerate(ys, 1):
        v = roster[str(y)]["doors"][word % 8]
        issued = (y, cut[y] + i)
        arrival = (v, cut[v] + 1)
        received = 3 + roster[str(v)]["incoming"].index(y)
        assert new[v] == bytes([31 * 8 + received]) and v not in paid
        graph[issued] = {(y, issued[1] - 1)}
        graph[arrival] = {issued, (v, cut[v])}
        paid.append(v)
    assert all(not new[v] for v in neighbours - set(paid))
    return graph, paid


def realize(graph, o, mark, target):
    """Explicit strictly ordered dates with O’s entries fixed and Y’s mark placed as requested."""
    scale = 4 * (len(graph) + 1)
    fixed = {v: v[1] * scale for v in graph if v[0] == o}
    assert (target * scale).denominator == 1
    fixed[mark] = int(target * scale)
    dates = {}
    for v in TopologicalSorter(graph).static_order():
        minimum = max((dates[p] + 1 for p in graph[v]), default=-2 * len(graph) * scale)
        if v in fixed:
            assert minimum <= fixed[v]
            minimum = fixed[v]
        dates[v] = minimum
    assert all(dates[p] < dates[v] for v in graph for p in graph[v])


def main():
    data = load(HERE / "pilot-reports.json.gz")
    original = ECHO["load"](HERE.parents[4] / "books.json.gz")["14"]
    roster = original["roster"]
    groups = {}
    windows = {}
    experiments = blanks = positive = 0
    for label, (y, f, o, p, k), ordinary, signed, axes in CLOCK["trials"]():
        guide, occ, dose, name = label.split("/")
        k_marks, f_marks = axes[:2]
        group = (guide, occ, dose)
        dates = []
        earlier, later = ECHO["clock_bounds"](
            ordinary, {v: v[1] for v in ordinary if v[0] == o}
        )
        for j in range(17, 23):
            r = data[label][str(j)]
            cuts = {int(h): n for h, n in r["cut"].items()}
            assert set(cuts) == {y, f, o, p}
            source = f_marks[j - 1]
            assert r["trigger"] == source[1] and cuts[y] >= source[1]
            shared = prefix(ordinary, cuts)
            assert source in shared
            silent, loud = r["reports"]
            _, quiet = append_report(shared, cuts, silent, y, roster)
            measured, payers = append_report(shared, cuts, loud, y, roster)
            assert len(payers) == 3 and o in payers
            experiments += 1
            blanks += o not in quiet
            R = cuts[o] + 1
            dates.append(R)
            selected = 22 if dose == "222" else 17
            if j != selected:
                continue
            low, high = ECHO["clock_bounds"](
                measured, {v: v[1] for v in measured if v[0] == o}
            )
            L, U = low[source], high[source]
            assert L == earlier[source] and U == R and signed[(o, L)][0] == y
            assert signed[(o, L)] in shared
            paid = f_marks[j - 1][1] - signed[(o, L)][1]
            assert paid > 0
            K = k_marks[j - 2][1]
            assert K <= cuts[o]
            previous = K - k_marks[j - 3][1]
            if guide == "bypass":
                assert o not in quiet
                for target in (Q(L) + Q(1, 4), Q(U) - Q(1, 4), Q(K + 2)):
                    realize(measured, o, source, target)
                windows[occ, dose, name] = (L - K, U - K, previous)
                positive += 1
        if name == "long":
            groups[group] = dates
        else:
            assert dates == groups[group]
    assert experiments == 192 and blanks == 180 and positive == 16 and len(groups) == 8
    expected = {
        ("0", "222"): (-2, 3, 3),
        ("1", "222"): (1, 7, 3),
        ("0", "233"): (-2, 3, 4),
        ("1", "233"): (1, 8, 4),
    }
    for (occ, dose, name), w in windows.items():
        assert w == expected[occ, dose]
    for dose in ("222", "233"):
        a, b, unit = expected["0", dose]
        c, d, other = expected["1", dose]
        assert unit == other
        print(
            dose,
            "sharp occupied-minus-vacant phase interval (O entries):",
            c - b,
            d - a,
            "; exact difference of report timestamps:",
            d - b,
        )
    affine_hits = 0
    worst_error = Q(0)
    for k, dates in sorted(groups.items()):
        lo, hi = dates[0], dates[-1]
        fit = [q for q in range(1, 5) if dates[q] == lo + Q(q, 5) * (hi - lo)]
        affine_hits += len(fit)
        worst_error = max(
            worst_error,
            *(abs(dates[q] - lo - Q(q, 5) * (hi - lo)) for q in range(1, 5)),
        )
        print("/".join(k), dates, "mean O entries per Y pilot interval:", Q(hi - lo, 5))
    assert affine_hits == 6 and worst_error == 1
    print(
        "Four-grant replies:",
        experiments,
        "zero-grant shots silent at O:",
        blanks,
        "exact interior affine matches:",
        affine_hits,
        "of",
        4 * len(groups),
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
