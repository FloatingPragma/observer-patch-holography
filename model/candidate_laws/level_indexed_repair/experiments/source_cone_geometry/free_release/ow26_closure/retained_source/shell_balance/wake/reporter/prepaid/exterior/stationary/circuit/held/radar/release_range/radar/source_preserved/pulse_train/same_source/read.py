"""Check the held joint reading on independently acquired quiet preparations."""

from collections import defaultdict
from fractions import Fraction
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
ORDER = run_path(str(HERE.parent / "order/read.py"))
TRAIN = ORDER["TRAIN"]
MOTION = run_path(
    str(
        next(p for p in HERE.parents if p.name == "free_release")
        / "source_motion/read.py"
    )
)


def read_arm(panel, material, arm):
    source, chart = panel["sources"], panel["roster"]
    trial = panel["trials"][arm]
    history = material["arms"][arm]
    assert trial["formation"] == history["formation"]
    opening = trial["opening_bids"]
    assert opening == history["bids"]
    costs = TRAIN["SOURCE"]["price"](opening, source, chart)
    assert costs == (2, 2 if arm == "blank" else 1)
    run = trial["continuation"]
    caller, mirror = edge = tuple(run["edge"])
    assert (caller % 1_000_000, mirror % 1_000_000) == (788046, 788043)
    assert run["opening_clocks"] == [[0, 0], [0, 0]]
    assert all(not trial["formation"].get(str(h)) for h in edge)
    assert set(run["rounds"]) == {"on_reply"}
    rows = run["rounds"]["on_reply"]
    assert len(rows) == 2
    ticks = defaultdict(int)
    spans = []
    for row in rows:
        assert row["returned"] and not row["cleared"]
        assert all(not row["words"].get(str(h)) for h in source)
        _, duration = TRAIN["read_round"](row["words"], chart, ticks, edge)
        assert duration is not None
        spans.append(duration)
        assert row["bids"] == opening
        assert TRAIN["SOURCE"]["price"](row["bids"], source, chart) == costs
    formed = arm == "C3"
    assert spans == ([2, 2] if formed else [1, 3])
    record = ORDER["clock_order"](rows, chart, edge)
    assert record[1] == [(0, 0), (2, 2), (5, 5)]
    nests = ORDER["nestings"](record)
    assert nests[1, 4, 2, 5] == (formed, not formed)
    lo, hi, incompatible, _, below, above = ORDER["band"](record, 0, 2)
    assert incompatible is None
    assert (lo, hi) == ((Fraction(1, 2), 1) if formed else (1, Fraction(3, 2)))
    q = (lo + hi) / 2
    offset = (max(i - q * j for i, j in below) + min(i - q * j for i, j in above)) / 2
    ORDER["verify_extension"](record, 0, 2, q, offset)
    # Verify that the reflector is literally the free-flight launcher;
    # trace its paid first step on the flight book, with its separate opening bid.
    shot = history["shots"][str(mirror)]
    assert MOTION["bid"](mirror, shot["bid"], material["roster"]) == (
        1,
        MOTION["flight"](mirror, shot["words"], material["roster"])[1],
    )
    return rows, nests, spans, (lo, hi)


def main():
    load = TRAIN["load"]
    quiet = load(HERE / "books.json.gz")
    flights = load(MOTION["HERE"] / "books.json.gz")
    assert set(flights) == set(quiet) == {"14", "18"}
    for width, panel in quiet.items():
        material = flights[width]
        assert panel["sources"] == material["sources"]
        chart = panel["roster"]
        for h in chart.keys() & material["roster"].keys():
            assert chart[h] == material["roster"][h]
        # Includes contact controls, common launcher, two radial signs, and
        # independent 96-grant work purchases by every required endpoint.
        squared = MOTION["observation"](material)
        observations = {arm: read_arm(panel, material, arm) for arm in MOTION["ARMS"]}
        blank, direct, formed = (observations[k] for k in MOTION["ARMS"])
        assert [r["words"] for r in blank[0]] == [r["words"] for r in direct[0]]
        assert blank[1] == direct[1]
        flips = [w for w in formed[1] if formed[1][w][0] and blank[1][w][1]]
        assert flips == [(1, 4, 2, 5)]
        assert not any(formed[1][w][1] and blank[1][w][0] for w in formed[1])
        print(
            f"Width {width}: echo {formed[2]} formed, {blank[2]} vacant and direct; "
            "opposite nesting; identical pre/post bids. "
            f"Flight work ranges squared: {squared}."
        )
    assert quiet["14"] == quiet["18"]
    print("Both collars reproduce the same echo, motion and source controls.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
