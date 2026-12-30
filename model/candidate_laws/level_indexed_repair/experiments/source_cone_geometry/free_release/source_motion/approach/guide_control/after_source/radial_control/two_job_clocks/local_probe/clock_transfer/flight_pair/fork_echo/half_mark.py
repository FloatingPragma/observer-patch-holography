"""Can any independently calibrated record identify the middle of K8 to K9?"""

from fractions import Fraction as Q
from graphlib import TopologicalSorter
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE.parent / "read.py"))


def specimen(base, occ):
    study = base["trials"]["ring"][occ]
    _, _, y, f, o = study["members"]
    run = study["runs"]["222/long"]
    graph, pages, paired, issues = R["ledger"](run, base["roster"])

    def received(home, donor):
        return [paired[t] for t in issues[donor] if paired[t][0] == home]

    X, F, K = received(15, 8), received(y, f), received(o, study["clocks"][str(o)])
    scale = len(graph) + 1
    axes = {
        n: (2 * j + phase) * scale
        for series, phase in ((K, 0), (F, -1), (X, -1))
        for j, n in enumerate(series, 1)
    }
    dates = {}
    for n in TopologicalSorter(graph).static_order():
        earliest = 1 + max((dates[p] for p in graph[n]), default=-scale)
        dates[n] = axes.get(n, earliest)
        assert earliest <= dates[n]
    dates = {n: Q(t, 2 * scale) for n, t in dates.items()}
    inside = [(o, i) for i in range(K[7][1] + 1, K[8][1])]
    assert all(8 < dates[n] < 9 for n in inside)
    return graph, dates, (X, F, K), inside


def check(graph, dates, series):
    assert all(dates[p] < dates[n] for n, ps in graph.items() for p in ps)
    for axis in series:
        assert all(dates[v] - dates[u] == 1 for u, v in zip(axis, axis[1:]))


def main():
    base = R["load"](HERE.parent / "books.json.gz")["14"]
    specimens = [specimen(base, occ) for occ in ("0", "1")]
    fractions = sorted(
        {t % 1 for _, dates, _, _ in specimens for t in dates.values() if t % 1}
    )
    eps = Q(1, 100)
    # Same monotone phase reassignment for both sources and every clock.
    for late in (False, True):
        phases = {
            r: (1 - eps if late else 0) + eps * j / (len(fractions) + 1)
            for j, r in enumerate(fractions, 1)
        }
        for graph, dates, series, inside in specimens:
            renamed = {n: t // 1 + phases.get(t % 1, 0) for n, t in dates.items()}
            check(graph, renamed, series)
            assert all(renamed[n] == j for j, n in enumerate(series[2], 1))
            assert all(
                (t % 1 > 1 - eps if late else t % 1 < eps)
                for t in renamed.values()
                if 8 < t < 9
            )
            assert all(8 < renamed[n] < 9 for n in inside)
    # Shift the entire X series either way. Less than half the least
    # positive gap on a cover-edge leaves all measured comparisons strict.
    gap = min(
        dates[n] - dates[p]
        for graph, dates, _, _ in specimens
        for n, ps in graph.items()
        for p in ps
    )
    for occ, (graph, dates, (X, F, K), inside) in enumerate(specimens):
        assert dates[X[8]] == dates[F[8]] == Q(17, 2)
        for shift in (gap / 2, -gap / 2):
            changed = dates | {n: dates[n] + shift for n in X}
            check(graph, changed, (X, F, K))
            assert changed[X[8]] - changed[F[8]] == shift
        print(
            "occupied",
            occ,
            "local O entries strictly between K8 and K9",
            len(inside),
            "all can lie in the first or final 1% of the interval; X9 can precede or follow F9.",
        )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
