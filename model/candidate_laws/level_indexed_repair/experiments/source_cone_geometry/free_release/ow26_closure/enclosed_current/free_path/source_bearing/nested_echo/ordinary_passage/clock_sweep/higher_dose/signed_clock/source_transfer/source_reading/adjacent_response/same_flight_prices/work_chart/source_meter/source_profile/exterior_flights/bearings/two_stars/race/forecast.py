"""Forecast from the archived q97 openings and the first forty matched releases."""

import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
OLD = HERE.parent / "repeated"
INSERT = OLD / "intervals/turns/relay/occupied/insert"
PRIOR = run_path(str(INSERT / "read.py"))
R = run_path(str(OLD / "read.py"))["R"]
LONG = "4,1,1,0,0"
PANEL = (None, 33, 52)
CHECK = (4, 184, 50, 14)


def trials(label):
    for u in PANEL:
        for emit in (True, False):
            yield f"21-{u}-{int(emit)}", 20, u, emit
    if label == LONG:
        for u in CHECK:
            for emit in (True, False):
                yield f"1-{u}-{int(emit)}", 0, u, emit


def predict():
    openings = PRIOR["load"]("books.json.gz", PRIOR["DIGEST"])
    trains = R["load"](OLD / "books.json.gz")["pairs"]
    forecasts = {}
    for label, panel in openings.items():
        roster = {int(k): v for k, v in panel["roster"].items()}
        opening = {int(k): a[:4] for k, a in panel["opening"].items()}
        sink = panel["sink"]
        train = trains[label]["train"]["shots"]
        flights = []
        for shot in train[:40]:
            flights.append(R["route"](shot["grant"][0], shot["books"], roster, sink)[0])
        cases = {}
        for name, n, donor, emit in trials(label):
            stocks, hands, credits, debits = zipcols(opening)

            def release(u):
                path = [u]
                while stocks[u]:
                    v = roster[u][0][hands[u]]
                    hands[u] = (hands[u]+1) % 3
                    debits[u] += 1
                    if v == sink:
                        return path + [v]
                    credits[v] += 1
                    path.append(v)
                    u = v
                stocks[u] = 1
                return path

            for i, path in enumerate(flights[:2*n]):
                assert release((7, 20)[i%2]) == path
            prep = release(donor) if donor is not None else []
            launch = {str(u): credits[u] for u in (7, 16, 18, 33, 52)}
            science = release(7) if emit else []
            reference = release(20)
            cases[name] = dict(launch=launch, paths=[prep, science, reference])
        forecasts[label] = cases
    return forecasts


def zipcols(opening):
    return [{k: a[i] for k, a in opening.items()} for i in range(4)]


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--freeze"]):
        raise SystemExit("Enable assertions. --freeze saves the forecast once.")
    data = predict()
    path = HERE / "forecast.json"
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")) + "\n"
    if sys.argv[1:]:
        with path.open("x") as f:
            f.write(raw)
    assert path.read_text() == raw
    for label, rows in data.items():
        for name, row in rows.items():
            prep, shot, ref = row["paths"]
            print(label, name, list(row["launch"].values()),
                  [u for u,v in zip(shot, shot[1:]) if v == 18],
                  [u for u,v in zip(ref, ref[1:]) if v == 18], len(shot))
