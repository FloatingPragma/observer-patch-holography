"""Determine all common one-hop durations consistent with three paid thirds."""

from fractions import Fraction as Q
from itertools import permutations, product
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
CLOCK = run_path(str(HERE.parent / "clock.py"))


def extremals(lines):
    """Keep undominated lines b + k*x on x>=0; b is in emitter-payment units."""
    best = None
    out = {}
    for slope, intercept in sorted(lines.items(), reverse=True):
        if best is None or intercept > best:
            out[slope] = intercept
            best = intercept
    return out


def add_line(lines, slope, intercept):
    lines[slope] = max(lines.get(slope, intercept), intercept)


def constraints(graph, paired, paid, primary_offsets=None):
    # Dates in thirds of a pilot turn; anchors refer to issue, hence no
    # latency offset at a pilot anchor. Each ordinary ticket's two ends
    # differ by a common unknown positive d, expressed in these units.
    _, _, _, _, parents, order, _ = CLOCK["OPTICS"]["prepare"](graph, ())
    shifts = primary_offsets or [0] * len(paid)
    anchors = {
        n: (axis, j - shifts[axis])
        for axis, ns in enumerate(paid)
        for j, n in enumerate(ns)
    }
    assert all(n in paired for n in anchors) and len(anchors) == sum(map(len, paid))
    bounds = {}
    past = {}
    for v in order:
        origins = {}
        for u, step in parents[v].items():
            for axis, lines in past[u].items():
                trend = origins.setdefault(axis, {})
                for k, b in lines.items():
                    add_line(trend, k + step, b)
        origins = {ch: extremals(d) for ch, d in origins.items()}
        if v in anchors:
            ch, index = anchors[v]
            for axis, lines in origins.items():
                into = bounds.setdefault((axis, ch), {})
                for k, b in lines.items():
                    add_line(into, k, b - index)
            # Paths through this fixed anchor are implied by concatenation.
            origins = {ch: {0: index}}
        past[v] = origins
    return {pair: extremals(d) for pair, d in bounds.items()}


def cycles(bounds):
    # Three free phase offsets. A strict solution exists iff every directed
    # cycle has negative total lower bound; simple cycles suffice.
    for count in (1, 2, 3):
        for path in permutations(range(3), count):
            if path[0] != min(path):
                continue
            spans = [
                bounds.get((path[i], path[(i + 1) % count]), {}) for i in range(count)
            ]
            for choices in product(*(d.items() for d in spans)):
                yield sum(k for k, b in choices), sum(b for k, b in choices), path


def solve(bounds):
    lo, hi = Q(0), None
    left = right = None
    for k, b, path in cycles(bounds):
        if k == 0:
            if b >= 0:
                return None, (k, b, path)
        elif k > 0:
            h = Q(-b, k)
            if hi is None or h < hi:
                hi, right = h, (k, b, path)
        else:
            h = Q(-b, k)
            if h > lo:
                lo, left = h, (k, b, path)
    if hi is not None and lo >= hi:
        return None, (left, right)
    return (lo, hi), (left, right)


def books():
    base = CLOCK["ECHO"]["load"](HERE.parents[3] / "books.json.gz")["14"]
    for guide, arms in base["trials"].items():
        for occ, panel in arms.items():
            _, _, y, f, o = panel["members"]
            k = panel["clocks"][str(o)]
            for name, book in panel["runs"].items():
                series = CLOCK["ECHO"]["FLIGHT"]["ledger"](book, base["roster"])
                yield (
                    f"{guide}/{occ}/{name}",
                    series,
                    (k, f, 8),
                    (o, y, 15),
                    panel,
                    book,
                    base["roster"],
                )


def main():
    cases = {}
    for name, (graph, _, paired, issues), donors, terminals, _, _, _ in books():
        paid = [issues[h] for h in donors]
        off = [
            next(i for i, event in enumerate(ns) if paired[event][0] == dst)
            for ns, dst in zip(paid, terminals, strict=True)
        ]
        orig = constraints(graph, paired, paid)
        phased = {
            (a, b): {k: v - off[a] + off[b] for k, v in lines.items()}
            for (a, b), lines in orig.items()
        }
        cases[name] = (orig, phased)
    for idx, title in enumerate(["book opening", "first payment to named terminal"]):
        for select in ["", "bypass/0", "bypass/1", "ring/0", "ring/1"]:
            merged = {}
            for name, both in cases.items():
                if not name.startswith(select):
                    continue
                b = both[idx]
                print_single = solve(b)[0]
                assert print_single == (0, Q(1, 2))
                for pair, lines in b.items():
                    combined = merged.setdefault(pair, {})
                    for k, v in lines.items():
                        add_line(combined, k, v)
            print(title, select or "all", solve(merged))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
