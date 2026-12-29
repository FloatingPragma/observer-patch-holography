"""Locate a whole triangle return between two consecutive receipts at 47."""

from argparse import ArgumentParser
from fractions import Fraction as Q
import json
from math import log, pi, sqrt
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
CLOCK = HERE.parents[2]
sys.path.insert(0, str(CLOCK))
from read_triangle import FREE, Reader, TRIANGLE, load, site_books  # noqa: E402


def first_gap(sites, flights):
    reader = Reader(sites)
    for n, words in enumerate(flights, 1):
        path, legs = reader.read(words, 47)
        assert path[-1] not in sites
        returns = [i for i, v in enumerate(path) if v == 47]
        # An earlier arrival in THIS flight opens the interval. The initial
        # admission at the owner is not used as a surrogate for a receipt.
        for start, end in zip(returns[1:], returns[2:]):
            survey = [v for v in path[start : end + 1] if v in TRIANGLE]
            if not {13, 51} <= set(survey):
                continue
            preceding, departure, arrival = legs[start - 1], legs[start], legs[end - 1]
            left, sent, right = preceding[2], departure[1], arrival[2]
            assert left[0] == sent[0] == right[0] == 47 and left[1] < sent[1] < right[1]
            assert left[2] == sent[2] == right[2] - 1
            assert all(v != 47 for v in path[start + 1 : end])
            return dict(
                grant=n,
                route=survey,
                hopCount=end - start,
                openTicket=preceding[0],
                openedAt=list(left),
                launchTicket=departure[0],
                launchedAt=list(sent),
                closeTicket=arrival[0],
                closedAt=list(right),
            )
    raise ValueError("No completed triangle in one registered receipt gap")


def run():
    free = load(FREE / "books.json.gz") | load(FREE / "held-books.json.gz")
    gaps = {}
    for key, arm in free.items():
        s, m = map(int, key.split("/"))
        sites = site_books(s, m)
        sign = sum(sites[h]["debit"] - sites[h]["credit"] - 3 for h in (0, 2, 4, 6)) % 2
        assert sign == m.bit_count() % 2
        gaps[key] = dict(parity=sign, **first_gap(sites, arm["flights"]))
    assert set(gaps) == {f"{s}/{m}" for s in range(1499, 1504) for m in range(16)}
    hits = gaps["1503/11"]
    assert (
        hits["grant"] == 13
        and hits["openTicket"] == (30, 1, 613)
        and hits["closeTicket"] == (70, 1, 603)
    )
    assert (hits["openedAt"][-1], hits["closedAt"][-1]) == (1853, 1854)
    # A neighbouring gap of equal credit length on this same paid trajectory.
    reader = Reader(site_books(1503, 11))
    for raw in free["1503/11"]["flights"][: hits["grant"]]:
        path, legs = reader.read(raw, 47)
    indices = [i for i, v in enumerate(path) if v == 47]
    cut = next(i for i in indices if i and legs[i - 1][2][2] == 1852)
    end = indices[indices.index(cut) + 1]
    assert path[cut : end + 1] == [47, 30, 47] and legs[end - 1][2][2] == 1853
    control = dict(
        route=path[cut : end + 1],
        openTicket=legs[cut - 1][0],
        closeTicket=legs[end - 1][0],
        credits=[legs[cut - 1][2][2], legs[end - 1][2][2]],
    )
    # Check that the optical report really supports cancelling seven pairs on 1503.
    optical = json.loads((HERE.parents[1] / "held-readings.json").read_text())[
        "results"
    ]

    def six(m):
        return tuple(
            row and row["localReferenceIntervals"]
            for h in (13, 51, 1)
            for mode in ("reply", "wait")
            for row in [optical[f"1503/{m}/{h}"][mode]]
        )

    assert [m for m in range(0, 16, 2) if six(m) != six(m + 1)] == [10]
    cap = 6 * sqrt(3) * log(3)
    # E[area odd] >= log(3)/(2 eta), and the local maximum area is
    # c² D²/(12 sqrt(3)); the exceptional branch instead needs 4 log(3)/eta.
    factor = Q(4) / Q(1, 2)
    assert factor == 8
    return dict(
        owners=[13, 47, 51],
        screen="bounded Level 202",
        areaDensityInNatsPerPlanckArea="1/4, supplied Einstein calibration",
        sigmaModularStep=2 * pi / (3 * log(3)),
        minimumOddMeanEtaCSquaredGapSquared=cap,
        minimumOddRMSInPlanckTime=2 * sqrt(cap),
        sixOnlyMinimumGapEtaCSquaredGapSquared=float(factor) * cap,
        sixOnlyMinimumExceptionalGapInPlanckTime=2 * sqrt(float(factor) * cap),
        sixOnlyThreeStampMinimumBinInPlanckTime=2 * sqrt(64 * log(3) / sqrt(3)),
        sameGrantShortExcursion=control,
        gaps=gaps,
    )


if __name__ == "__main__":
    ap = ArgumentParser(description=__doc__)
    ap.add_argument("--record", action="store_true")
    opts = ap.parse_args()
    if not __debug__:
        ap.error("Assertions required")
    raw = json.dumps(run(), indent=2) + "\n"
    out = HERE / "gap-readings.json"
    if opts.record:
        out.write_text(raw)
    assert raw == out.read_text()
    print(
        "All eighty single-gap triangle tours replay from locally paired payment words."
    )
