"""Recover sharp affine period bounds from two local clocks' signed comparisons."""

from fractions import Fraction as Q
from itertools import combinations
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
ECHO = run_path(str(HERE.parent / "read.py"))


def periods(brackets):
    # A clock origin a must put a+jf above every applicable lower
    # bound and below every upper bound, strictly.
    lower, upper = {}, {}
    for (i, (li, ui)), (j, (lj, uj)) in combinations(brackets.items(), 2):
        if lj is not None and ui is not None:
            lower[i, j] = Q(lj - ui, j - i)
        if uj is not None and li is not None:
            upper[i, j] = Q(uj - li, j - i)
    lo, hi = max(Q(0), max(lower.values())), min(upper.values())
    assert 0 < lo < 1 < hi
    for f in (lo, hi, Q(1)):
        left = max(
            lower_mark - j * f
            for j, (lower_mark, _) in brackets.items()
            if lower_mark is not None
        )
        right = min(
            upper_mark - j * f
            for j, (_, upper_mark) in brackets.items()
            if upper_mark is not None
        )
        assert left <= right
        if f == 1:
            assert left < Q(-1, 2) < right
    return lo, hi


def interval_after(brackets, number):
    # Beyond the last standard, every slope number-j below is positive.
    # Hence both extreme dates approach their extrema at the period endpoints.
    assert number > max(brackets)
    lo, hi = periods(brackets)
    return (
        max(
            lower_mark + (number - j) * lo
            for j, (lower_mark, _) in brackets.items()
            if lower_mark is not None
        ),
        min(
            upper_mark + (number - j) * hi
            for j, (_, upper_mark) in brackets.items()
            if upper_mark is not None
        ),
    )


def run():
    book = ECHO["load"](HERE.parent.parent / "books.json.gz")
    assert book["14"] == book["18"]
    panel = book["14"]
    ratios, forecasts = {}, []
    for guide, group in panel["trials"].items():
        by_name = {}
        for occupied, sample in group.items():
            y, f, o = sample["members"][-3:]
            for name, trial in sample["runs"].items():
                graph, _, paired, issues = ECHO["FLIGHT"]["ledger"](
                    trial, panel["roster"]
                )

                def receipts(h, source):
                    return [paired[n] for n in issues[source] if paired[n][0] == h]

                K = receipts(o, sample["clocks"][str(o)])
                F = receipts(y, f)
                assert len(K) == len(F) == 153
                low, high = ECHO["clock_bounds"](
                    graph, dict(zip(K, range(1, 154), strict=True))
                )
                bounds = {j: (low.get(n), high.get(n)) for j, n in enumerate(F, 1)}
                # Comparisons with later K marks cannot enter the training set.
                train = {
                    j: (
                        lower_mark
                        if lower_mark is not None and lower_mark <= 80
                        else None,
                        upper_mark
                        if upper_mark is not None and upper_mark <= 80
                        else None,
                    )
                    for j, (lower_mark, upper_mark) in bounds.items()
                    if j <= 76
                }
                by_name[occupied, name] = (
                    periods(bounds),
                    interval_after(train, 149),
                    bounds[149],
                    (bounds[149][0] - bounds[21][1], bounds[149][1] - bounds[21][0]),
                )
        for name in group["0"]["runs"]:
            a, b = by_name["0", name], by_name["1", name]
            # Independent origins and rates; strict bounds on the ratio of periods.
            ratios[guide, name] = b[0][0] / a[0][1], b[0][1] / a[0][0]
            if (guide, name) == ("ring", "222/long"):
                assert a[0] == (Q(71, 72), Q(74, 73)) and b[0] == (
                    Q(139, 141),
                    Q(149, 147),
                )
                assert a[3] == (125, 130) and b[3] == (126, 131)
                print(
                    "Fixed ring, vacant and occupied: (period, forecast, independent bracket)",
                    a,
                    b,
                )
            for training, test in ((a, b), (b, a)):
                lo, hi = training[1]
                lower_mark, upper_mark = test[2]
                assert lo < hi and lower_mark is not None and upper_mark is not None
                assert max(lo, lower_mark) < min(hi, upper_mark)
                forecasts.append((lo, hi, lower_mark, upper_mark))
    print(
        "Period-ratio envelope over preparations",
        min(v[0] for v in ratios.values()),
        max(v[1] for v in ratios.values()),
        "fixed ring",
        ratios["ring", "222/long"],
    )
    print(
        "Held forecasts",
        len(forecasts),
        "range of endpoints",
        min(a for a, *_ in forecasts),
        max(b for _, b, _, _ in forecasts),
        "signed brackets",
        sorted(
            {(lower_mark, upper_mark) for _, _, lower_mark, upper_mark in forecasts}
        ),
        "wholly covered",
        sum(
            lo <= lower_mark and upper_mark <= hi
            for lo, hi, lower_mark, upper_mark in forecasts
        ),
    )
    assert len(forecasts) == 32
    assert all(lo <= left < right <= hi for lo, hi, left, right in forecasts)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    run()
