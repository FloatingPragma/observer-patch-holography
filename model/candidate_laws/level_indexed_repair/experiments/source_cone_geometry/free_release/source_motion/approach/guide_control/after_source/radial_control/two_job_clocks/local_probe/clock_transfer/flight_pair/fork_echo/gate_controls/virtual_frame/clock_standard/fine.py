"""Read W's fractional clock settings against three emitters' individual payments."""

from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
T = run_path(str(HERE / "timing.py"))


def phases(bounds, hop, *, margin=True):
    # Longest lower bounds with a strict margin. Rational b and k*d put
    # every nonzero cycle gap on a grid. At most three edges per simple cycle.
    from math import lcm

    den = 1
    for lines in bounds.values():
        for k, v in lines.items():
            den = lcm(den, Q(v + k * hop).denominator)
    pad = Q(int(margin), 4 * den)
    origin = [Q(0)] * 3
    for _ in origin:
        for (a, b), lines in bounds.items():
            lower = max(v + k * hop for k, v in lines.items()) + pad
            origin[b] = max(origin[b], origin[a] + lower)
    assert all(
        origin[b] >= origin[a] + v + k * hop + pad
        for (a, b), lines in bounds.items()
        for k, v in lines.items()
    )
    return origin


def split(bounds, interval, idx):
    # F time of issue = X origin + offset + F issue index.
    # A constant transfer duration cancels at W.
    offset = interval + idx[2] - idx[1]
    families = [0, 2, 2]
    shifts = [0, offset, 0]
    merged = {}
    for (a, b), lines in bounds.items():
        pair = families[a], families[b]
        dest = merged.setdefault(pair, {})
        for k, v in lines.items():
            T["add_line"](dest, k, v + shifts[a] - shifts[b])
    return merged, shifts


def check(graph, paired, paid, origins, hop, *, margin=True):
    # A complete strictly ordered dating; use integer scaled replications.
    from math import lcm

    _, _, start, endpoint, parents, order, _ = T["CLOCK"]["OPTICS"]["prepare"](
        graph, ()
    )
    anchors = {
        n: origins[q] + j for q, series in enumerate(paid) for j, n in enumerate(series)
    }
    scale = lcm(hop.denominator, *(o.denominator for o in origins)) * (len(order) + 1)
    d = int(hop * scale)
    dates = {}
    for v in order:
        earliest = max(
            (dates[p] + step * d + int(margin) for p, step in parents[v].items()),
            default=-2 * len(order) * scale,
        )
        dates[v] = int(anchors[v] * scale) if v in anchors else earliest
        assert dates[v] >= earliest
    full = {v: dates[start[v]] + endpoint[v] * d for v in graph}
    assert all(full[p] + int(margin) <= full[v] for v, ps in graph.items() for p in ps)
    assert all(full[b] - full[a] == d for a, b in paired.items())
    return full, scale


def main():
    totals = {}
    for name, (graph, pg, paired, issues), donors, _, _, _, _ in T["books"]():
        paid = [issues[h] for h in donors]
        (w,) = (h for h in pg if h % 10**6 == 788049)
        idx = [0] + [
            next(i for i, t in enumerate(paid[j]) if paired[t][0] == w) for j in (1, 2)
        ]
        original = T["constraints"](graph, paired, paid)
        for cut in (Q(0), Q(1, 2), Q(1)):
            bounds, shift = split(original, 3 * cut, idx)
            interior = cut == Q(1, 2)
            # Four weak corners and one strict centre. All order inequalities
            # are affine, hence every interior pair is realized by mixing
            # corner histories with a positive amount of the strict centre.
            for hop in (Q(1, 4),) if interior else (Q(0), Q(1, 2)):
                group = phases(bounds, hop, margin=interior)
                origin = [group[0], group[2] + shift[1], group[2]]
                full, scale = check(graph, paired, paid, origin, hop, margin=interior)
                got = [
                    [full[paired[n]] for n in paid[j] if paired[n][0] == w]
                    for j in (1, 2)
                ]
                assert all(f - x == scale * 3 * cut for f, x in zip(*got, strict=True))
                totals.setdefault((cut, hop), []).append(name)
    for k, v in totals.items():
        print(k, len(v), v[:1])


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
