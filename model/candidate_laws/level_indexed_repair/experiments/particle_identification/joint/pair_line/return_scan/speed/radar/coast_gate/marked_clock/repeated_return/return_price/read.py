"""Read the returned unit through the receiving doors and the original restored task."""

from copy import deepcopy
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
CYCLE = run_path(str(HERE.parent / "read.py"))
OPT = run_path(str(CYCLE["OPTICAL"] / "read.py"))
J, X, A = CYCLE["J"], CYCLE["X"], OPT["A"]


def records(cut):
    return {str(k): v for k, v in cut.items()}


def read(row, cycle, reference):
    assert row["launch"] == reference["ref"] == cycle["launch"]
    assert row["initial"] == cycle["first"]
    chart = cycle["charts"]
    CYCLE["registered_charts"](chart)
    cut = {int(k): v.copy() for k, v in row["initial"].items()}
    for n, payer in enumerate((J, J, J, J, J, X, X)):
        purchase = CYCLE["purchase"](cut, chart, payer, held=n == 2)
        assert purchase == row["preparation"][n]
        if n == 2:
            assert purchase == cycle["first_return"]["held"]
    assert len(row["preparation"]) == 7
    assert cut[X][0] == 1
    cut[X][0] -= 1
    assert records(cut) == row["common"]
    roster = {int(u): cols for u, cols in reference["roster"].items()}
    opening = {int(u): tuple(s) for u, s in reference["first"].items()}
    modes = row["rows"]
    assert set(modes) == {"released", "held_at_j", "collected_at_x", "replacement"}
    prices = {}
    endpoints = {}
    for mode, panel in modes.items():
        local = deepcopy(cut)
        if mode == "held_at_j":
            assert panel["delivered"] is None
        else:
            paid = CYCLE["purchase"](local, chart, J)
            assert paid == panel["delivered"]
            assert [tick[:2] for tick in paid["tickets"]] == [[J, X]]
        if mode == "collected_at_x":
            local[X][0] -= 1
        assert records(local) == panel["local"]
        assert panel["sink_increase"] == 8 - (mode == "released")
        start = opening | {u: tuple(s[:2]) for u, s in local.items()}
        stock = local[X][0]
        baseline = reference["rows"]["optical" if stock else "A"]
        assert set(panel["bills"]) == set(baseline) == set(panel["restored"])
        for key, stages in panel["bills"].items():
            ap, xp = map(int, key.split("/"))
            ok = OPT["score"](roster, stages)
            assert ok == ((ap, xp) == (1, 2 - stock))
            if mode != "held_at_j":
                assert stages[: len(baseline[key])] == baseline[key]
            grants = [
                [A] * ap,
                [X] * xp,
                [OPT["PROBES"][1]],
                [OPT["M"]],
                [OPT["K"]],
                [OPT["B"], OPT["M"]],
            ]
            end, lane = OPT["trace"](
                roster, start, grants, stages, panel["opening_lane"]
            )
            assert lane == panel["restored"][key][2]
            if ok:
                endpoints[mode] = (end, lane)
                prices[mode] = sum(map(len, grants))
                for u, payer in ((32674317, 32674328), (32676871, 32676868)):
                    assert OPT["BASE"]["incoming"](roster, u, stages[-1]) == [payer]
                if mode != "held_at_j":
                    assert panel["restored"][key][:2] == [True, True]
    assert prices == dict(released=7, held_at_j=8, collected_at_x=8, replacement=7)
    assert (
        endpoints["released"] == endpoints["replacement"] == endpoints["collected_at_x"]
    )
    assert modes["released"]["bills"] == modes["replacement"]["bills"]
    assert modes["released"]["bills"]["1/1"] == modes["collected_at_x"]["bills"]["1/2"]
    assert endpoints["held_at_j"] != endpoints["released"]
    assert modes["held_at_j"]["restored"]["1/2"][:2] == [True, False]


if __name__ == "__main__":
    assert __debug__
    data = CYCLE["load"](HERE / "books.json.gz")
    cycles = CYCLE["load"](HERE.parent / "books.json.gz")
    anchors = CYCLE["load"](CYCLE["OPTICAL"] / "books.json.gz")
    assert set(data) == {"-1", "1"}
    for sense, row in data.items():
        read(row, cycles[f"work/{sense}"], anchors[f"{sense}/flight"])
    print(
        "Original restored job: seven grants with the returned deposit, eight with it withheld."
    )
    print(
        "Commissioning, bilateral passage, work assays and matched final working apparatus verified."
    )
