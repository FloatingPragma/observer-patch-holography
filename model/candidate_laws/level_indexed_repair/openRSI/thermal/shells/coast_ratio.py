"""Four-momentum forecasts from coast ratios. See COAST_RATIO.md."""

from collections import Counter
from fractions import Fraction as F
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
B = run_path(str(HERE / "ballast.py"))
SOLVE = run_path(str(HERE / "donor_price.py"))["solve"]
GROUPS = {
    "Y": (1350,),
    "Z": (1852,),
    "D": (720,),
    "E": (4230,),
    "A": (2136, 2136, 3647),
    "B": (1854, 1854, 3647),
    "C": (1354, 720),
    "T": (1475,) * 15,
}
ANCHORS = (
    "Y",
    "Z",
    "A",
    "YZ",
    "YA",
    "ZA",
    "D",
    "YD",
    "B",
    "YB",
    "AC",
    "YAC",
    "ACT",
    "YACT",
    "EACT",
    "EBCT",
)


def pair(m, rm, n, rn):
    """Solve for two null projections relative to the low preparation."""
    assert m > 0 and n > 0 and n != m and rm != rn
    u, v = (rm - 1) / m, (rn - 1) / n
    b = (u - v) / (rn - rm)
    a = u + rm * b
    assert min(a, b) >= 0
    return a, b


def projection(groups, a, b):
    return (F(1) + sum(a[i] for i in groups)) / (1 + sum(b[i] for i in groups))


def unequal(r):
    """Two projections per group without assuming a common unit."""
    columns = list(GROUPS)
    rows = []
    for arm, x in r.items():
        row = {columns.index(i): 1 for i in arm}
        row.update({len(columns) + columns.index(i): -x for i in arm})
        rows.append(row)
    try:
        v = SOLVE(rows, [x - 1 for x in r.values()])
    except StopIteration:
        return None
    assert min(v) >= 0
    return dict(zip(columns, v[:8], strict=True)), dict(
        zip(columns, v[8:], strict=True)
    )


def check_panel(runs):
    totals = Counter()
    labels = []
    for (home, j, k, arm), (mass, _) in runs.items():
        # The coast under test would end before the pulse and assay grants.
        units = mass - Counter({"H": 1, home: 1})
        n = units.total()
        assert mass.total() == n + 2
        totals[n] += 1
        if k == 21:  # donor panel, including distinct ways to fill the same seat
            assert n == 21 and home == 2893
            continue
        label = "".join({1350: "Y", 1852: "Z", 720: "D", 4230: "E"}[u] for u in arm)
        if k:
            label += "B" if j == 5 else "A"
        if k >= 5:
            label += "C"
        if k == 20:
            label += "T"
        assert units == Counter(u for i in label for u in GROUPS[i])
        labels.append(label)
    assert totals == {
        0: 1,
        1: 3,
        2: 2,
        3: 4,
        4: 12,
        5: 12,
        6: 12,
        7: 8,
        20: 4,
        21: 221,
        22: 4,
    }
    assert len(labels) == 74 and len(set(ANCHORS)) == 16 and set(ANCHORS) <= set(labels)
    return labels, totals


def examples(labels, totals):
    # Synthetic projections, with low at rest. Relative clock gain is arbitrary.
    gain = F(17, 13)
    readings = {n: gain * F(30000 + 2 * n, 30000 + n) for n in totals}
    ratio = {n: x / readings[0] for n, x in readings.items()}
    a, b = pair(1, ratio[1], 20, ratio[20])
    assert (a, b) == (F(2, 30000), F(1, 30000))
    assert all(ratio[n] == (1 + n * a) / (1 + n * b) for n in totals)
    assert ratio[21] == F(30042, 30021)
    assert (1 + 21 * a) * (1 + 21 * b) == F(30042 * 30021, 30000**2)
    assert ratio[21] != ratio[20]
    # Noncollinear control. Known bearings in the low rest frame.
    signs = ((1, 0, 0), (-1, 0, 0), (0, 1, 0), (0, 0, 1))

    def ray(d):
        return F(10 + sum(k * x for k, x in zip(d, (1, 2, 3), strict=True)), 30000)

    projections = [ray(d) for d in signs]
    recovered = []
    for v in projections[1:]:
        x, y = pair(
            1,
            (1 + projections[0]) / (1 + v),
            20,
            (1 + 20 * projections[0]) / (1 + 20 * v),
        )
        assert x == projections[0]
        recovered.append(y)
    energy = (projections[0] + recovered[0]) / 2
    p = (projections[0] - energy, recovered[1] - energy, recovered[2] - energy)
    assert energy**2 - sum(k * k for k in p) == F(86, 30000**2)
    # Unequal admissions. This example tests algebra only, without postulating
    # that the example has a conserved extension to every worker.
    first = {
        i: F(j, 500) for i, j in zip(GROUPS, (3, 4, 5, 6, 9, 11, 12, 43), strict=True)
    }
    second = {
        i: F(j, 500) for i, j in zip(GROUPS, (1, 2, 3, 2, 4, 5, 7, 24), strict=True)
    }
    r = {s: projection(s, first, second) for s in labels}
    inferred = unequal({s: r[s] for s in ANCHORS})
    assert inferred == (first, second)
    assert all(projection(s, *inferred) == r[s] for s in labels)
    assert projection("YZACT", *inferred) != r["YACT"]
    assert unequal({s: F(1) for s in ANCHORS}) is None


def check():
    if not __debug__:
        raise SystemExit("Enable assertions.")
    run_path(str(HERE / "fourth_price.py"))["check"]()
    load, r = B["L"], B["R"]
    _, links, hand, _, loads, _, stored = r["A"]["load"]()
    support = B["archive"](r["FILE"], load["DIGEST"])
    crossing = B["archive"](r["CROSS_FILE"], B["X"]["DIGEST"])
    assert [rev for rev, _ in stored] == [False, True]
    for (rev, trials), (flag, small), (key, large) in zip(
        stored, support, crossing, strict=True
    ):
        assert rev == key == flag
        runs = B["panel"](links, hand, loads, rev, trials, small, large)
        labels, totals = check_panel(runs)
        examples(labels, totals)
        print(
            "reverse",
            rev,
            "283 job preparations, 74 group checks, synthetic coast ratios",
        )


if __name__ == "__main__":
    check()
