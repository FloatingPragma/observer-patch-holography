"""Read the uniquely funded science route, the two paid echo books and the independent ruler."""

from collections import defaultdict
from fractions import Fraction as Q
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
RECOIL = HERE.parents[1]
ROUND = RECOIL / "equal_impulse/round_trip"
READ = run_path(str(ROUND / "read.py"))
ASSAY = run_path(str(HERE.parent / "read.py"))["assay"]
RULER = run_path(str(ROUND.parent / "incoming/common_ruler/read.py"))
GRAVITY = (
    HERE.parents[4]
    / "source_cone_geometry/free_release/ow26_closure/retained_source"
    / "shell_balance/wake/reporter/prepaid/exterior/stationary/circuit/held/radar"
    / "release_range/radar/source_preserved/pulse_train"
)
ORDER = run_path(str(GRAVITY / "order/read.py"))
TRAIN = ORDER["TRAIN"]


def load(path):
    with gzip.open(path, "rt") as stream:
        return json.load(stream)


def read_flight(mode, trial, original):
    held = mode in ("through", "divert")
    if not held:
        assert trial["pilot"] == original["pages"]
    admissions = trial["admissions"]
    assert admissions[0] == [2027, 1] and trial["funding"]["2027"] == 1
    if held:
        assert admissions == [[2027, 1], [1996, 0]]
        assert trial["funding"] == {"1996": 2, "2027": 1}
        # 1996 opens vacant; its first grant restores an ordinary holding.
        # The second is the single excess admitted as the driver in histories.
    else:
        assert all(n == 1 for n in trial["funding"].values())
    charts = trial["charts"]
    row = dict(
        original,
        granted=admissions,
        donors=[u for u, _ in admissions],
        near={u: v["doors"] for u, v in charts.items()},
        priority={u: v["incoming"] for u, v in charts.items()},
        pages=trial["pilot"],
    )
    contacts, (route,) = READ["histories"](row, "hit" if held else mode, "long")
    path = original["path"]
    assert route["outer"] == original["outer"]
    target = route["target"]
    returned = target[-1] == 2042
    assert target == (path + path[-2::-1] + [2042] if returned else path + [2037])
    assert returned == (mode not in ("divert", "solo"))
    if returned:
        assert contacts[2027].index(("in", 2004)) < contacts[2027].index(("in", 2030))
    if held:
        assert route["driver"] == (
            [1996, 1999, 1994, 2037] if returned else [1996, 1619]
        )
    catcher = str(target[-1])
    assert catcher not in trial["clearance"]
    return returned


def echo(trial, caller):
    edge = (caller, 2004 if caller == 2027 else 2027)
    chart = trial["charts"]
    rows = trial["echoes"][str(caller)]
    assert len(rows) == 2
    clock = defaultdict(int)
    spans = [TRAIN["read_round"](row["words"], chart, clock, edge)[1] for row in rows]
    record = ORDER["clock_order"](rows, chart, edge)
    lo, hi, bad, _, below, above = ORDER["band"](record, 0, 2)
    assert bad is None
    if lo < hi:
        q = (lo + hi) / 2
        origin = (
            max(i - q * j for i, j in below) + min(i - q * j for i, j in above)
        ) / 2
        ORDER["verify_extension"](record, 0, 2, q, origin)
    if caller == 2004:
        assert not (set(map(int, rows[0]["words"])) & {1996, 1999, 1994, 2037, 2042})
    return spans, (lo, hi)


def main():
    data = load(HERE / "books.json.gz")
    original = load(ROUND / "books.json.gz")
    modes = {"hit", "local", "preset", "solo", "through", "divert"}
    assert set(data) == {f"{m}/{p}" for m in modes for p in (0, 1)}
    for key, trial in sorted(data.items()):
        mode, priority = key.split("/")
        held = mode in ("through", "divert")
        base = original[f"0/3/{'hit' if held else mode}/long/{priority}"]
        returned = read_flight(mode, trial, base)
        if held:
            other = data[f"{'divert' if mode == 'through' else 'through'}/{priority}"]
            cuts = trial["bids"]
            assert cuts["closed"] == other["bids"]["closed"]
            charts = {
                u: [r["doors"], r["incoming"]] for u, r in trial["charts"].items()
            }
            assert set(cuts["opening"]) == {"1996", "1619"}
            assert set(cuts["closed"]) == {"2037", "2042"}
            for cut, sites in cuts.items():
                for u, assays in sites.items():
                    costs = [ASSAY(bid, int(u), charts) for bid in assays]
                    assert costs == ([4, 3, 2] if cut == "opening" else [3])
        forward, band = echo(trial, 2004)
        reverse, reverse_band = echo(trial, 2027)
        first = 1 if returned else 2
        assert forward == ([first, first] if priority == "0" else [first, 3])
        if held and priority == "0":
            assert reverse == ([3, 3] if returned else [2, 3])
            assert band == ((0, Q(1, 2)) if returned else (Q(1, 3), 1))
            assert reverse_band == ((Q(2, 3), Q(5, 4)) if returned else (Q(1, 3), 1))
            # Forward and reciprocal reverse use one convention: period 2027 / 2004.
            if returned:
                assert band[1] < 1 / reverse_band[1]
            finite, green = RULER["responses"](trial["ruler"])
            for m, fork_range in ((finite, Q(299, 384)), (green, Q(7, 9))):

                def squared(v):
                    return m[2027, 2027] + m[v, v] - m[2027, v] - m[v, 2027]

                assert squared(2004) == Q(19, 36) and squared(1994) == fork_range
        print(
            f"{key:10s} target ends at {2042 if returned else 2037}; "
            f"2004 {forward}, 2027 {reverse}"
        )
    # Verify protocol transfer against the gravity team's two quiet collars.
    run_path(str(GRAVITY / "same_source/read.py"))["main"]()


if __name__ == "__main__":
    assert __debug__
    main()
