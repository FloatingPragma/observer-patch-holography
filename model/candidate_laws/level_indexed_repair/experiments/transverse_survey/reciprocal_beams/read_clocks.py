"""Use two straight-path trains in one bank to eliminate arbitrary clock origins."""

from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from read_beams import (  # noqa: E402
    AMP,
    CUT,
    GATES,
    after_source,
    book,
    follow_columns,
    load,
    model,
    stamp,
)


from clock_witness import fit_straight  # noqa: E402


def all_pairs(data):
    lower_bounds = []
    upper_bounds = []
    for home, (paths, stamps) in data.items():
        direct = (6, 1, 2, 9) if home == 6 else (9, 2, 1, 6)
        clocks = [
            (r[1][2], r[3][2]) if home == 6 else (r[3][2], r[1][2])
            for path, r in zip(paths, stamps)
            if path == direct
        ]
        for i, (a, b) in enumerate(clocks):
            for c, d in clocks[i + 1 :]:
                p, q = c - a, d - b
                assert p >= 0 and q >= 0
                lower_bounds.append(Fraction(p - 1, q + 1))
                if q > 1:
                    upper_bounds.append(Fraction(p + 1, q - 1))
    return max(lower_bounds), min(upper_bounds)


def spans(data):
    seen = {}
    for g, want in ((6, (6, 1, 2, 9)), (9, (9, 2, 1, 6))):
        paths, dates = data[g]
        picked = [(i, r) for i, r in enumerate(paths) if r == want]
        if len(picked) < 2:
            seen[g] = dict(number=len(picked))
            continue
        first, last = picked[0][0], picked[-1][0]
        launch = dates[last][1][2] - dates[first][1][2]
        landing = dates[last][3][2] - dates[first][3][2]
        a, b = (launch, landing) if g == 6 else (landing, launch)
        assert a > 0 and b > 1
        seen[g] = dict(
            number=len(picked),
            first=stamp(dates[first], first),
            last=stamp(dates[last], last),
            spanAt6=a,
            spanAt9=b,
        )
    return seen


def lower(seen):
    if any(x["number"] < 2 for x in seen.values()):
        return None
    (p, q), (u, v) = sorted(
        ((c["spanAt6"], c["spanAt9"]) for c in seen.values()),
        key=lambda row: Fraction(*row),
        reverse=True,
    )
    exact = Fraction(p * v - u * q, q + v)
    cost = Fraction((p - 1) * (v - 1) - (u + 1) * (q + 1), q + v)
    return dict(
        ratioAt6To9=[str(Fraction(s["spanAt6"], s["spanAt9"])) for s in seen.values()],
        exactCredits=str(exact),
        oneCreditWindows=str(max(0, cost)),
    )


def run():
    # Two synthetic steady clocks admit a fixed ratio and zero drift.
    assert (
        lower(
            {
                6: dict(number=2, spanAt6=12, spanAt9=4),
                9: dict(number=2, spanAt6=15, spanAt9=5),
            }
        )["exactCredits"]
        == "0"
    )
    dual = load(HERE / "dual-books.json.gz")
    result = {}
    for seed in (1501, 1502):
        src = load(
            CUT / "nested_sources/books-202-1501.json.gz"
            if seed == 1501
            else AMP / "parity_report/recovery/held/books.json.gz"
        )
        sites = {int(h): v for h, v in src["sites"].items()}
        _, columns, _ = model(sites)
        for m in range(16):
            state = after_source(
                sites, book(src["modes"]["location"]["runs"][str(m)]["words"])
            )
            assert set(dual[f"{seed}/{m}"]) == {"block", "alternate"}
            for mode, raw in dual[f"{seed}/{m}"].items():
                measurements = follow_columns(state, raw, (6, 9), False)
                combined = Counter(
                    path[-1] for paths, _ in measurements.values() for path in paths
                )
                assert all(combined[h] == columns[6][h] + columns[9][h] for h in GATES)
                seen = spans(measurements)
                low, high = all_pairs(measurements)
                result[f"{seed}/{m}/{mode}"] = row = dict(
                    spans=seen,
                    driftLowerBound=lower(seen),
                    allPairRatioBounds=[str(low), str(high)],
                )
                if mode == "alternate":
                    assert low <= Fraction(11, 10) <= high
                    row["causalFit"] = fit_straight(state, raw, measurements)
                else:
                    assert high < low
                    assert Fraction(row["driftLowerBound"]["oneCreditWindows"]) > 35
    return result


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Enable assertions")
    raw = json.dumps(run(), sort_keys=True, separators=(",", ":")) + "\n"
    path = HERE / "clock-readings.json"
    if args.record:
        path.write_text(raw)
    assert raw == path.read_text()
    print("64 joint clock windows replayed through bilateral tickets.")
