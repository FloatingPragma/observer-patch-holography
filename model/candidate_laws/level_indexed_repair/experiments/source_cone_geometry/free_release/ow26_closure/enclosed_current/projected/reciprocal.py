"""Predict central-minus-displaced current from endpoint purchases alone."""

from fractions import Fraction as Q
from pathlib import Path
from collections import Counter
import gzip
import json
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
projected = run_path(str(HERE / "read.py"))
baseline = projected["baseline"]


def archive(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def forecasts(panel, dose, sources):
    roster = {int(u): r for u, r in panel["roster"].items()}
    edges = baseline["cut_contacts"](roster, panel["sink"])
    purchases = {
        int(k.split("/")[0]): baseline["tickets"](p, roster, panel["sink"])[1]
        for k, p in panel["ruler"].items()
        if k.endswith(f"/{dose}")
    }
    return {
        s: {
            (u, v): Q(
                purchases[u][0] - purchases[u][s] - purchases[v][0] + purchases[v][s], 3
            )
            for depth in (3, 4, 5)
            for u, v in edges[depth][1]
        }
        for s in sources
    }


def check(panel, shots, dose, predictions):
    roster = {int(u): r for u, r in panel["roster"].items()}
    take = baseline["tickets"]
    centre, _ = take(panel["books"][f"central/{dose}"], roster, panel["sink"])
    counts = Counter()
    errors = Counter()
    for s, estimates in predictions.items():
        flow, _ = take(shots[str(s)][str(dose)], roster, panel["sink"])
        for (u, v), predicted in estimates.items():
            actual = centre[u, v] - centre[v, u] - flow[u, v] + flow[v, u]
            error = abs(actual - predicted)
            errors[error] += 1
            counts["resolved"] += abs(actual) > 2
            counts["correct"] += abs(actual) > 2 and actual * predicted > 0
    return counts, errors


def main(forecast_only=False):
    panels = archive(HERE.parent / "books.json.gz")
    frozen = {}
    for key, panel in panels.items():
        sites = panel["roster"]["0"][0]
        assert len(sites) == 3 and panel["displaced"] in sites
        for dose in (24, 96):
            frozen[key, dose] = forecasts(panel, dose, sites)
    if forecast_only:
        return
    shots = archive(HERE / "neighbours.json.gz")
    assert panels.keys() == shots.keys()
    for kind in ("original", "held"):
        counts = Counter()
        errors = Counter()
        for key, panel in panels.items():
            known = panel["displaced"]
            new = shots[key]
            assert set(map(int, new)) == set(panel["roster"]["0"][0]) - {known}
            for dose in (24, 96):
                if kind == "original":
                    trials = {
                        str(known): {str(dose): panel["books"][f"displaced/{dose}"]}
                    }
                else:
                    trials = new
                predicted = {int(s): frozen[key, dose][int(s)] for s in trials}
                read, err = check(panel, trials, dose, predicted)
                counts.update(read)
                errors.update(err)
        print(
            kind,
            "comparisons",
            errors.total(),
            "maximum error",
            max(errors),
            "outside two payments",
            sum(n for e, n in errors.items() if e > 2),
            "resolved signs",
            counts["correct"],
            counts["resolved"],
        )
        expected = (684, 2, 116, 116) if kind == "original" else (1368, 2, 264, 264)
        assert (
            errors.total(),
            max(errors),
            counts["resolved"],
            counts["correct"],
        ) == expected


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--forecasts"]):
        raise SystemExit(
            "Enable assertions. Optional --forecasts uses the calibration only."
        )
    main(bool(sys.argv[1:]))
