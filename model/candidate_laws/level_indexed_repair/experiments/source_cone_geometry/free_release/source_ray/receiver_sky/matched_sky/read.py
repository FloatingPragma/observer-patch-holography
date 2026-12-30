"""Compare signed arrival ports, two independent echoes and source-matched purchases."""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE.parent / "read.py"))
load = R["load"]
STATIONS = (10, 15, 101)


def counts(words, chart):
    drains = R["OLD"]["certify_column"](words, chart)
    return Counter(
        (int(h), b % 8)
        for h, raw in words.items()
        for b in bytes.fromhex(raw)
        if b % 8 < 3
    ), drains


def geometric(columns, chart):
    measured = {}
    drains = {}
    for label, book in columns.items():
        measured[label], drains[label] = counts(book, chart)
    squares = {}
    for n in (48, 96):

        def paid(h, k):
            return sum(
                measured[f"{h}/{n}"][k, i] - measured["10/0"][k, i] for i in range(3)
            )

        squares[n] = tuple(
            F(paid(a, a) + paid(b, b) - paid(a, b) - paid(b, a), 3 * n)
            for a, b in combinations(STATIONS, 2)
        )
    return measured, drains, squares


def check_science(arm, entry, name, start, sources, chart, bids):
    science = entry["science"]
    assert entry["bids"] == bids and set(map(int, science)).isdisjoint(sources)
    local = R["events"](science, 10, chart, start["local"]["10"][1:])
    assert entry["end_clock"] == list(local[-1][3:])
    if name.startswith("radar"):
        target = int(name[5:])
        label = f"10/{target}/6/0"
        orig = start["radar"][label]
        assert orig["words"] == science and orig["heard"] == entry["heard"]
        echo = R["echo"](start, chart, label, orig)
        assert echo.direct and echo.heard_from == 10 and echo.returning_from == target
        assert echo.target_receipts == 0 and echo.target_issues == 1
        assert echo.caller_receipts == {15: 1, 101: 2}[target]
        return
    expected = {
        "15": [(True, 8, 15, 1, 0)],
        "115": [(True, 16, 101, 1, 0)],
        "both": [(True, 8, 15, 1, 0), (False, 8, 27, 1, 1), (True, 16, 101, 2, 1)],
        "flipped": [(True, 16, 15, 1, 0), (False, 16, 27, 1, 1), (True, 8, 101, 2, 1)],
        "plain": [(True, 0, 15, 1, 0), (False, 0, 27, 1, 1), (True, 0, 101, 2, 1)],
    }
    assert local == expected[name]
    if name in ("15", "115"):
        path = R["OLD"]["path"](int(name), science, chart)
        assert path == ([15, 10] if name == "15" else [115, 124, 101, 10])


def analyze(panel, old):
    chart = panel["roster"]
    sources = panel["sources"]
    total = Counter({10: 6, 15: 1, 101: 1, 115: 1})
    admitted = {
        "15": [15],
        "115": [115],
        "both": [15, 115],
        "flipped": [15, 115],
        "plain": [15, 115],
        "radar15": [10] * 6,
        "radar101": [10] * 6,
    }
    all_gross, geom = {}, {}
    for arm, t in panel["trials"].items():
        experiment = t["continuation"]
        donor = experiment["donor"]
        assert str(donor).endswith("788060")
        expected_source = Counter(
            {donor: 0 if arm == "C3" else 3, sources[1]: 0 if arm == "direct" else 1}
        )
        assert Counter(experiment["source_extra"]) == +expected_source
        start = old["trials"][arm]["continuation"]["loaded"]
        assert t["opening_bids"] == start["opening_bids"]
        source_work, _ = counts(t["formation"], chart)
        cases = experiment["cases"]
        assert set(cases) == set(admitted)
        for name, entry in cases.items():
            work, loss = counts(entry["science"], chart)
            assert loss == 0
            check_science(arm, entry, name, start, sources, chart, t["opening_bids"])
            for setting, survey in entry["surveys"].items():
                combined = Counter(survey["extra"]) + Counter(admitted[name])
                assert combined == total + (
                    expected_source if setting == "formation" else Counter()
                )
                measured, drains, squares = geometric(survey["columns"], chart)
                assert not any(drains.values())
                # Add the original source formation and the science prefix so
                # all gross totals start at the same quiet reference cut.
                gross = {lab: cnt + work + source_work for lab, cnt in measured.items()}
                scope = (arm if setting == "exposure" else "all", setting)
                if scope in all_gross:
                    assert all_gross[scope] == gross
                else:
                    all_gross[scope] = gross
                if (arm, setting) in geom:
                    assert geom[arm, setting] == squares
                geom[arm, setting] = squares
        for setting in ("exposure", "formation"):
            squares = geom[arm, setting]
            print(
                arm,
                setting,
                [tuple(int(x * 3 * n) for x in squares[n]) for n in (48, 96)],
                "degrees",
                [round(R["angle"](squares[n]), 5) for n in (48, 96)],
            )
    for control in ("blank", "direct"):
        for n, smaller in ((48, True), (96, False)):
            a, b = [
                R["cos_squared"](geom[arm, "exposure"][n]) for arm in ("C3", control)
            ]
            assert a > b if smaller else a < b
    assert (
        geom["C3", "formation"]
        == geom["blank", "formation"]
        == geom["direct", "formation"]
    )
    return geom


def main():
    raw = load(HERE / "books.json.gz")
    old = load(HERE.parent / "books.json.gz")
    assert raw["14"]["trials"] == raw["18"]["trials"]
    # Both widths purchased byte-identical complete science and survey books.
    assert all(
        raw["14"]["roster"][h] == raw["18"]["roster"][h] for h in raw["14"]["roster"]
    )
    analyze(raw["18"], old["18"])
    print("Both sources distinguished on the same two receipts; direct-echo ratio 2/1.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
