"""Freeze the joint prediction and collect two notebooks from each common bank."""

import argparse
from collections import Counter
from hashlib import sha256
from pathlib import Path
import runpy
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from words import DONORS, QUERIES, forecast, load, packed, save  # noqa: E402

native = runpy.run_path(str(HERE.parent / "held/acquire.py"))


def single(cold, donor):
    fund = Counter(QUERIES)
    if donor is not None:
        fund[donor] += 1
    b = native["reserve"](cold, fund)
    start = [len(cold.words(u)) for u in (0, 1)]
    cycle_start = None
    for turn, site in enumerate((donor, *QUERIES)):
        if site is not None:
            native["advance_reserved"](b, [site])
        assert b.settled
        if turn == 0:
            cycle_start = b.credit + b.debit
        if turn == 12:
            assert cycle_start is not None
            cycle = [b.words(u)[cycle_start[u] :].tobytes().hex() for u in range(38)]
    # Absolute local admission indices and the physical journals, with no
    # remote markings, lengths, clearance ranks or remote timestamps.
    pair = []
    for u in (0, 1):
        marks = [[i, list(ns)] for (h, i), ns in b.funding_log.items() if h == u]
        pair.append(dict(book=b.words(u)[start[u] :].tobytes().hex(), grants=marks))
    return dict(hubs=pair, cycle=cycle)


def collect(cal, frozen):
    panels = []
    for row in cal["openings"]:
        cold = native["native_open"](row["seed"], row["reverse"])
        assert [cold.words(u).tobytes().hex() for u in range(38)] == row["books"]
        panels.append([single(cold, donor) for donor in DONORS])
    return dict(forecastSHA256=sha256(packed(frozen)).hexdigest(), panels=panels)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("stage", choices=("freeze", "measure"))
    ap.add_argument("--record", action="store_true")
    a = ap.parse_args()
    if not __debug__:
        ap.error("Enable assertions")

    def verify(name, value):
        if a.record:
            save(name, value)
        assert load(name) == value

    if a.stage == "freeze":
        cal = native["calibrate"](range(6000, 6016))
        verify("calibration.json.gz", cal)
        verify("forecasts.json.gz", forecast(cal))
        print("Frozen all 1,248 joint forecasts before measurement.")
    else:
        cal = load("calibration.json.gz")
        frozen = load("forecasts.json.gz")
        assert forecast(cal) == frozen
        verify("books.json.gz", collect(cal, frozen))
        print("Reproduced 1,248 native common histories, two books apiece.")
