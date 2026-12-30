"""Purchase an independent side clock on the original four K21 preparations."""

import argparse
from pathlib import Path
from runpy import run_path
from unittest.mock import patch

HERE = Path(__file__).resolve().parent
BASE = run_path(str(HERE.parent / "acquire.py"))
TRAIN, FORK = BASE["TRAIN"], BASE["FORK"]
N = TRAIN["N"]
PAY = FORK["ECHO"]["FLIGHT"]["NATIVE"]["PAY"]


def price(bank, home, pages, chart):
    watched = {home, *chart[home][0]}
    result = []
    for amount in range(3):
        funds = {home: amount}
        trial = N["reserve"](bank, funds)
        N["advance_reserved"](trial, funds, limit=0)
        ticket = PAY(trial, home)
        result.append(pages(bank, trial, watched))
        if ticket is not None:
            return result
    raise AssertionError("one service costs at most two credits")


def survey(bank, chart, homes, count):
    y, f, o, p = homes
    assert (y, f, o, p) == (199, 202, 208, 12)
    core = {f, y, *chart[f][0], *chart[y][0]}
    assert set(chart[p][1]) == {15, 25, y}
    source = 185
    assert source in chart[o][0]
    pages = TRAIN["LIVE"]["pages"]
    opening = price(bank, source, pages, chart)
    result = []
    for donor in (None, 25, 15):
        supply = dict.fromkeys(core, 3090)
        if donor is not None:
            supply[donor] = 3090
        assert BASE["capacity"](bank, supply) < 160 * 1024**2
        closing = []

        def expanded(start, end, watched):
            if not closing:
                closing.extend(price(end, source, pages, chart))
            return pages(start, end, set(watched) | {25, 15, source})

        with patch.dict(TRAIN["LIVE"], pages=expanded):
            shot = TRAIN["expose"](
                bank, chart, (f, y), "on", common_funding=supply, count=count
            )
        shot.update(donor=donor, openingSource=opening, closingSource=closing)
        result.append(shot)
    return result


if __name__ == "__main__":
    args = argparse.ArgumentParser(description=__doc__)
    args.add_argument("count", type=int, choices=(513, 1025))
    args.add_argument("--record", action="store_true")
    opts = args.parse_args()
    if not __debug__:
        raise SystemExit("Enable assertions.")
    data = FORK["acquire"](14, lambda *a: survey(*a, opts.count))
    TRAIN["CLOCK"]["LAB"]["archive"](
        HERE / f"side-{opts.count}.json.gz", data, opts.record
    )
    print("Replayed four K21 preparations and twelve paid side-clock exposures.")
