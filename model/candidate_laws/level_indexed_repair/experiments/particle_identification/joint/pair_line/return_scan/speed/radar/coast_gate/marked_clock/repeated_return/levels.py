"""Transport the paid work-mount cycles on the certified 1940 catch to Levels 12–202."""

from collections import Counter
from copy import deepcopy
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
CYCLE = run_path(str(HERE / "read.py"))
OPTICAL = CYCLE["OPTICAL"]
IMPACT = run_path(str(OPTICAL / "incident_burst/levels.py"))
G = IMPACT["G"]
SITES, J = CYCLE["SITES"], CYCLE["J"]


def charts_on_each_level(charts):
    roster = {u: tuple(charts[str(u)][0]) for u in SITES}
    for level in range(12, 203):
        image = {
            v: IMPACT["image"](v, level) for u, ds in roster.items() for v in (u, *ds)
        }
        assert len(image) == len(set(image.values()))
        # All six stations retain their names on face zero for this continuation.
        # Other physical faces of the incoming optical flight use the upstream map.
        assert all(image[u] == u for u in SITES)
        assert not G["compare"](roster, level, IMPACT["image"])
        for u, ds in roster.items():
            address = image[u]
            assert not G["drains"](level, address)
            doors = tuple(G["door"](level, address, i)[0] for i in range(3))
            assert doors == tuple(image[v] for v in ds)
            inlets = sorted(v for v in doors if not G["drains"](level, v))
            assert inlets == [image[v] for v in charts[str(u)][1]]
        # The four enrolled live receivers retire receipts immediately; they
        # are distinct from the law's preset drained homes and its fallback.
        assert 139 + 7 * 257 < 20 * 4**level and len(G["protected"](level)) <= 7


def induction(row, initial):
    # All exterior receivers retire the fresh unit before their lane can spend
    # it. Only J or X can issue, independently of the starting service lane.
    # The issue and receipt ordinals count events; neither selects a next door.
    after = deepcopy(initial)
    for trial in row["shots"][:8]:
        assert CYCLE["purchase"](after, row["charts"], J) == trial
    assert all(after[u][:2] == initial[u][:2] for u in SITES)
    advances = {u: [after[u][i] - initial[u][i] for i in (2, 3)] for u in SITES}
    assert advances == {
        J: [9, 1],
        CYCLE["X"]: [3, 3],
        CYCLE["B"]: [0, 3],
        CYCLE["C"]: [0, 3],
        CYCLE["D"]: [0, 1],
        CYCLE["R"]: [0, 1],
    }
    assert all(
        row["final"][str(u)][2:]
        == [initial[u][i] + 32 * advances[u][i - 2] for i in (2, 3)]
        for u in SITES
    )
    # Reapplying the same eight transitions gives these same increments, for
    # every finite funded repeat with sufficient journal and counter capacity.


def main():
    # Establish the cross-root source, intervening priorities and original
    # work and signed standards, including detector apertures outside these six.
    IMPACT["main"]()
    data = CYCLE["load"](HERE / "books.json.gz")
    work = CYCLE["load"](OPTICAL / "books.json.gz")
    standards = CYCLE["load"](OPTICAL / "two_analysers/books.json.gz")
    for sense in (-1, 1):
        row = data[f"work/{sense}"]
        earlier = work[f"{sense}/flight"]
        route = CYCLE["OPT"]["path_and_doors"](sense)
        assert route[0] == 1940 and route[-1] == CYCLE["X"]
        assert set(earlier["roster"]) >= set(map(str, SITES))
        assert all(row["charts"][str(u)] == earlier["roster"][str(u)] for u in SITES)
        assert all(row["first"][str(u)][:2] == earlier["first"][str(u)] for u in SITES)
        charts_on_each_level(row["charts"])
        initial = CYCLE["check_opening"](
            row,
            "work",
            sense,
            route,
            earlier,
            standards[f"{sense}/1"]["meter_start"],
            {},
        )
        sends, receives = Counter(route[:-1]), Counter(route[1:])
        for u, (stock, hand, debit, credit) in initial.items():
            assert (debit, credit) == (sends[u], receives[u])
            # The surplus is admitted at 1940, outside this apparatus.
            assert stock + debit - credit in (0, 1)
            if debit:
                first = route.index(u)
                assert (
                    row["charts"][str(u)][0].index(route[first + 1]) + debit
                ) % 3 == hand
        CYCLE["repeat"](row, "work", initial)
        induction(row, initial)
    print(
        "Complete levels 12–202: both prepared 1940 flights and all six work-mount charts,"
    )
    print(
        "32 measured repeats, four return controls and four target probes transfer exactly."
    )
    print(
        "After 8 grants each working door and holding repeats, giving all finite funded prefixes."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
