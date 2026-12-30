"""Forecast every one-unit release on the measured 202/2026 post-source roster."""

from collections import Counter
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
LAB = HERE.parent
P = run_path(str(LAB / "predict.py"))
KEY = "202/2026"
KNOWN = {1, 2, 8, 9}


def inputs():
    load = P["load_file"]
    tr = load(LAB / "training.json.gz")[KEY]
    lab = load(LAB.parent / "books.json.gz")[KEY]
    other = load(LAB.parent / "projected/neighbours.json.gz")[KEY]
    roster = {int(u): pair for u, pair in tr["roster"].items()}
    assert set(tr["buyers"]) == KNOWN
    return tr, roster, lab["sink"], P["source_pages"](lab, other, 3, 96)


def predict():
    tr, roster, sink, source = inputs()
    filled, door = P["starting_survey"](tr, roster, sink)
    shots, sent = P["tickets"](source, roster, sink)
    received = Counter()
    for (_, v), n in shots.items():
        received[v] += n
    assert (set(sent) | set(received)) - {sink} <= filled.keys()
    free = {u: n+96*(u == 3)+received[u]-sent[u] for u, n in filled.items()}
    turns = {u: (i+sent[u]) % 3 for u, i in door.items()}
    assert len(free) == 235 and set(free.values()) == {0, 1}
    sites = {u for u, n in free.items() if n}
    assert len(sites) == 151 and KNOWN <= sites
    assert all(v in free or v == sink for u in sites for v in roster[u][0])
    return {str(u): P["local_route"](u, roster, sink, free, turns) for u in sorted(sites)}


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Use --record only to freeze forecasts.")
    output = HERE / "predictions.json.gz"
    pages = predict()
    if sys.argv[1:]:
        data = json.dumps(pages, sort_keys=True, separators=(",", ":")).encode()
        with output.open("xb") as file:
            file.write(gzip.compress(data, mtime=0))
    assert P["load_file"](output) == pages
    print(len(pages), "release forecasts from bids and source records alone.")
