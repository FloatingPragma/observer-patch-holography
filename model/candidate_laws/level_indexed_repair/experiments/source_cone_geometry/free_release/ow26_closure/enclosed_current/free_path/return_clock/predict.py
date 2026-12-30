"""Select the spare contacts and forecast intervals from prior price surveys."""

from collections import Counter
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE.parent / "predict.py"))
load = LAB["load_file"]


def choose(path, roster, sink):
    sites = {}
    visited = set(path)
    for h in sorted(visited-{sink}):
        times = [i for i, v in enumerate(path) if v == h]
        spare = set(roster[h][0])-visited-{sink}
        if len(times) > 1 and spare:
            k, = spare
            i, j = times
            assert (j-i) % 2 == 0
            sites[str(h)] = [k, (j-i)//2]
    return sites


def predict():
    routes = LAB["predict"]()
    assert routes == load(HERE.parent / "forecasts.json.gz")
    forecasts = {}
    old = load(HERE.parent.parent / "books.json.gz")
    training = load(HERE.parent / "training.json.gz")
    counts = Counter()
    for key, cases in routes.items():
        roster = {int(u): w for u, w in training[key]["roster"].items()}
        sink = old[key]["sink"]
        forecasts[key] = {}
        for case, paths in cases.items():
            path = paths["source_only_and_reverse"]
            sites = choose(path, roster, sink)
            forecasts[key][case] = sites
            counts["paths"] += 1
            counts["eligible"] += bool(sites)
            counts["launchers"] += str(path[0]) in sites
            counts["intervals"] += len(sites)
    assert counts == {"paths": 192, "eligible": 122, "launchers": 45, "intervals": 365}
    print(counts)
    return forecasts


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Use --record only on initial enrollment.")
    result = predict()
    path = HERE / "forecasts.json.gz"
    if sys.argv[1:]:
        data = json.dumps(result, sort_keys=True, separators=(",", ":")).encode()
        with path.open("xb") as file:
            file.write(gzip.compress(data, mtime=0))
    assert load(path) == result
