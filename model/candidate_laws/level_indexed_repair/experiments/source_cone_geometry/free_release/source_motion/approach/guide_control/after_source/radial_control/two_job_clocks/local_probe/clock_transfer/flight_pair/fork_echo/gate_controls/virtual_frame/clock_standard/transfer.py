"""Freeze clock settings on early receipts and test the later signed order."""

from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
FINE = run_path(str(HERE / "fine.py"))
T = FINE["T"]


def fixed_range(b, key, hop):
    return max(intercept + slope * hop for slope, intercept in b[key].items())


def crop(graph, paired, paid, count, early):
    # Crop whole bilateral tickets. No anchor or notebook entry on the
    # excluded side can supply an inequality to the other test.
    _, _, start, _, parents, order, _ = T["CLOCK"]["OPTICS"]["prepare"](graph, ())
    forbidden = {v for ns in paid for v in (ns[count:] if early else ns[:count])}
    if early:
        for v in order:
            if any(p in forbidden for p in parents[v]):
                forbidden.add(v)
    else:
        for v in reversed(order):
            if v in forbidden:
                forbidden.update(parents[v])
    remaining = {v for v in graph if start[v] not in forbidden}
    trimmed = {v: ps & remaining for v, ps in graph.items() if v in remaining}
    matched = {v: w for v, w in paired.items() if v in remaining and w in remaining}
    series = [[v for v in ns if v in matched] for ns in paid]
    starts = [ns.index(s[0]) for ns, s in zip(paid, series, strict=True)]
    assert all(
        s == ns[j : j + len(s)] for j, s, ns in zip(starts, series, paid, strict=True)
    )
    assert all(
        (j + len(s) <= count if early else j >= count)
        for j, s in zip(starts, series, strict=True)
    )
    return trimmed, matched, series, starts


def main():
    hop = Q(1, 4)  # one twelfth-turn in payment units
    early, late = {}, {}
    controls = {}
    replays = {}
    for name, (g, pg, paired, issues), donors, ends, _, _, _ in T["books"]():
        group, holding, pattern, run = name.split("/")
        paid = [issues[h] for h in donors]
        (w,) = (h for h in pg if h % 10**6 == 788049)
        wphase = [0] + [
            next(i for i, t in enumerate(paid[j]) if paired[t][0] == w) for j in (1, 2)
        ]
        pphase = [
            next(i for i, t in enumerate(ns) if paired[t][0] == to)
            for ns, to in zip(paid, ends, strict=True)
        ]
        if (pattern, run) == ("222", "long"):
            train, pairs, first, starts = crop(g, paired, paid, 228, True)
            assert starts == [0, 0, 0]
            before = T["constraints"](train, pairs, first)
            bounds, shift = FINE["split"](before, Q(3, 2), wphase)
            low, high = (
                fixed_range(bounds, (0, 2), hop),
                -fixed_range(bounds, (2, 0), hop),
            )
            assert low < high
            early[group, holding] = (low, high, (low + high) / 2)
            before_primary = T["constraints"](train, pairs, first, pphase)
            controls[group, holding, "early"] = before_primary
        held, pairs, last, starts = crop(g, paired, paid, 228, False)
        after = T["constraints"](held, pairs, last, [-s for s in starts])
        if (pattern, run) == ("222", "long"):
            controls[group, holding, "late"] = T["constraints"](
                held, pairs, last, [i - s for i, s in zip(pphase, starts, strict=True)]
            )
        bounds, shift = FINE["split"](after, Q(3, 2), wphase)
        replays[name] = (held, pairs, last, starts, shift)
        late[name] = (
            fixed_range(bounds, (0, 2), hop),
            -fixed_range(bounds, (2, 0), hop),
        )
    counts = {}
    for name, (lo, hi) in late.items():
        group, holding, _, _ = name.split("/")
        pred = early[group, holding][2]
        accepted = lo < pred < hi
        counts.setdefault((group, holding), []).append((name, accepted))
        assert accepted
        held, pairs, last, starts, shift = replays[name]
        origin = [0, pred + shift[1], pred]
        late_origin = [t + i for t, i in zip(origin, starts, strict=True)]
        FINE["check"](held, pairs, last, late_origin, hop)
    for key, ids in counts.items():
        print(
            key,
            "early interval and frozen midpoint in paid thirds:",
            early[key],
            "successful future books",
            sum(ok for _, ok in ids),
            "of",
            len(ids),
            "misses",
            [name for name, ok in ids if not ok],
        )
    # Offset H is date of F's first pilot issue minus date of K's first pilot
    # issue, toward Y and O respectively. A later block subtracts the same
    # number of complete cycles on every source axis, leaving H unchanged.
    vacant = controls["bypass", "0", "late"]
    occupied = controls["bypass", "1", "early"]
    assert vacant[1, 0][1] == 0 and occupied[0, 1][1] == 1
    for group in ("ring", "bypass"):
        for src in ("0", "1"):
            united = {}
            for part in (
                controls[group, src, "early"],
                controls[group, str(1 - int(src)), "late"],
            ):
                for pair, lines in part.items():
                    for k, v in lines.items():
                        T["add_line"](united.setdefault(pair, {}), k, v)
            print(
                "early source to opposite held source",
                group,
                src,
                T["solve"](united)[0],
            )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
