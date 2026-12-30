"""Cross-check the provisional clock interpretation against an independently purchased ruler."""

from fractions import Fraction as F
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
FLIGHT = run_path(str(HERE.parent / "source_motion/read.py"))
TIMING = run_path(str(HERE / "reciprocal.py"))
TRAIN = TIMING["TRAIN"]


def main():
    clocks = TRAIN["load"](
        TIMING["PREFIX_FILE"].parents[1] / "same_source/books.json.gz"
    )
    flights = FLIGHT["load"](FLIGHT["HERE"] / "books.json.gz")
    for width, panel in clocks.items():
        material = flights[width]
        assert material["sources"] == panel["sources"]
        c = panel["sources"][1]
        _, buyers = FLIGHT["compare"](material)
        work = run_path(str(FLIGHT["SOURCE"].parents[1] / "read.py"))["calibration"](
            material["survey"], buyers, material["roster"]
        )[96]
        bands = {}
        rate_ratios = {}
        for arm, trial in panel["trials"].items():
            run = trial["continuation"]
            h, t = edge = tuple(run["edge"])
            assert trial["formation"] == material["arms"][arm]["formation"]
            assert trial["opening_bids"] == material["arms"][arm]["bids"]
            assert (work[h, c], work[t, c], work[h, t]) == (
                F(385, 288),
                F(374, 288),
                F(2, 3),
            )
            rows = run["rounds"]["on_reply"]
            order = TIMING["PREFIX"]["R"]["clock_order"](rows, panel["roster"], edge)
            lo, hi, impossible, *_ = TIMING["PREFIX"]["R"]["band"](order, 0, 2)
            assert impossible is None
            bands[arm] = (lo, hi)
            witness = (F(3, 4), F(1, 16)) if arm == "C3" else (F(21, 16), F(-57, 32))
            assert TIMING["accepts"](
                TIMING["prepare"](rows, panel["roster"], edge, "echo"),
                *witness,
                F(1, 8),
            )
            rate_ratios[arm] = 1 / witness[0]  # equal intrinsic proper period per tick
        assert bands == {
            "C3": (F(1, 2), 1),
            "blank": (1, F(3, 2)),
            "direct": (1, F(3, 2)),
        }
        assert rate_ratios["C3"] == F(4, 3)
        for arm in ("blank", "direct"):
            assert rate_ratios["C3"] / rate_ratios[arm] == F(7, 4)
            # Marginal ratios from strict event order alone, without selecting a transit.
            assert (bands[arm][0] / bands["C3"][1], bands[arm][1] / bands["C3"][0]) == (
                1,
                3,
            )
        print(
            width,
            "reflector closer to C on the work survey; comparative rate factor 7/4 on the frozen ruler.",
        )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
