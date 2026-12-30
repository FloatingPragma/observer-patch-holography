"""Forecast two additional work bids on the same incoming receipts."""
from itertools import combinations
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
PARENT = run_path(str(HERE.parent / "forecast.py"))
EXTRA = (0,10)
BID = 6


def make():
    profile = PARENT["PROFILE"]
    start, hands, roster, sink, _ = profile["PRIOR"]["input_opening"]()
    purchase = profile["PRIOR"]["OLD"]["after_purchase"]
    groups = {}
    for case in PARENT["CASES"]:
        _, stock, phase = profile["settle"](case[:4], start, hands, roster, sink)
        if case[4]:
            _, _, stock, phase = purchase(27, case[4], stock, phase, roster, sink)
        group = {}
        for buyer, (_, centre, back, side) in PARENT["JUNCTIONS"].items():
            _, _, cleared, ready = purchase(buyer,1,stock,phase,roster,sink)
            sites = sorted((5, centre, back, side, *EXTRA))
            issues = {u:purchase(u,BID,cleared,ready,roster,sink)[1] for u in sites}
            squared = [issues[u][u]+issues[v][v]-issues[u][v]-issues[v][u] for u,v in combinations(sites,2)]
            group[str(buyer)] = dict(sites=sites, squared=squared, denominator=3*BID)
        groups[PARENT["FLIGHTS"]["label"](case)] = group
    return groups


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--freeze"]):
        raise SystemExit("Enable assertions. --freeze writes a new forecast.")
    text = json.dumps(make(),indent=2)+"\n"
    f = HERE/"forecast.json"
    if sys.argv[1:]:
        with f.open("x") as target:
            target.write(text)
    assert f.read_text() == text
    print("Six surveyed homes at each of the six previously identified incoming receipts.")
