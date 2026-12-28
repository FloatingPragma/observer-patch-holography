"""Check both counted routes on exactly the same prior four-unit spacetime chart."""

import argparse
from itertools import pairwise
import json
from read import HERE, data


def check():
    charts = data(HERE.parent / "four_body_field" / "charts.json.gz")
    tracks = json.loads((HERE / "readings.json").read_text())["calibratedCharts"]
    native = next(c for c in data(HERE / "books.json.gz") if c["seed"] == 1901)
    result = []
    for r in tracks:
        plan = r["base"] + [r["source"]]
        chart = next(c for c in charts if c["seed"] == r["seed"] and c["plan"] == plan)
        points = {
            tuple(k): v
            for k, v in zip(chart["events"], chart["integerCoordinates"], strict=True)
        }
        row = dict(plan=plan, spatialCoordinates=chart["dimension"])
        for kind in ("actualFundingPath", "causalCurrent"):
            endpoints = []
            for u, side, n in r[kind]:
                endpoints.append((u, side, n, 0))
                if native["opening"][str(u)]["near"][side] != native["sink"]:
                    endpoints.append((u, side, n, 1))
            intervals = []
            for a, b in pairwise(endpoints):
                t, *delta = [q - p for p, q in zip(points[a], points[b], strict=True)]
                interval = t * t - sum(x * x for x in delta)
                assert t > 0 and interval > 0
                intervals.append(interval)
            row[kind] = dict(
                issues=len(r[kind]),
                verifiedFutureTimelikeLegs=len(intervals),
                minimumSquaredInterval=min(intervals),
            )
        result.append(row)
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    r = check()
    raw = json.dumps(r, indent=2) + "\n"
    path = HERE / "chart.json"
    if args.record:
        path.write_text(raw)
    assert path.read_text() == raw
    print(r)
