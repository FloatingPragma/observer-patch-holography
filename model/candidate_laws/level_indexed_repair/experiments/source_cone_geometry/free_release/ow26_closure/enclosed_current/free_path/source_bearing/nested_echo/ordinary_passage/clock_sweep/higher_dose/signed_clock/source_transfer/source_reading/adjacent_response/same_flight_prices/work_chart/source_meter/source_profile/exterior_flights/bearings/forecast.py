"""Predict four observers' marginal work rulers at a free signal's incoming receipt."""
from itertools import combinations
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
FLIGHTS = run_path(str(HERE.parent / "forecast.py"))
PROFILE = FLIGHTS["P"]
BIDS = (3, 6, 12)
JUNCTIONS = {
    7: (1, 16, 7, 29),
    52: (16, 18, 35, 9),
}
CASES = (*FLIGHTS["POSITIVE"], FLIGHTS["EQUIVALENT"])


def make():
    start, hands, roster, sink, _ = PROFILE["PRIOR"]["input_opening"]()
    purchase = PROFILE["PRIOR"]["OLD"]["after_purchase"]
    tables = {}
    for case in CASES:
        _, stock, phase = PROFILE["settle"](case[:4], start, hands, roster, sink)
        if case[4]:
            _, _, stock, phase = purchase(27, case[4], stock, phase, roster, sink)
        panels = {}
        for buyer, (cut, centre, back, side) in JUNCTIONS.items():
            _, _, cleared, ready = purchase(buyer, 1, stock, phase, roster, sink)
            sites = sorted((5, centre, back, side))
            bids = {}
            for n in BIDS:
                works = {u: purchase(u, n, cleared, ready, roster, sink)[1] for u in sites}
                bids[str(n)] = [works[u][u]+works[v][v]-works[u][v]-works[v][u]
                                for u,v in combinations(sites,2)]
            panels[str(buyer)] = dict(cut=cut, sites=sites, squared_numerators=bids)
        tables[FLIGHTS["label"](case)] = panels
    assert tables["3,3,0,0,0"] == tables["4,0,1,0,1"]
    for buyer in JUNCTIONS:
        first, second = (tables[FLIGHTS["label"](case)][str(buyer)] for case in CASES[:2])
        assert first["squared_numerators"]["6"] == second["squared_numerators"]["6"]
    return tables


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--freeze"]):
        raise SystemExit("Enable assertions. --freeze writes the forecast.")
    text = json.dumps(make(), indent=2) + "\n"
    target = HERE / "forecast.json"
    if sys.argv[1:]:
        with target.open("x") as f:
            f.write(text)
    assert target.read_text() == text
    print("Frozen six work ranges at each incoming receipt for both probes on three preparations.")
