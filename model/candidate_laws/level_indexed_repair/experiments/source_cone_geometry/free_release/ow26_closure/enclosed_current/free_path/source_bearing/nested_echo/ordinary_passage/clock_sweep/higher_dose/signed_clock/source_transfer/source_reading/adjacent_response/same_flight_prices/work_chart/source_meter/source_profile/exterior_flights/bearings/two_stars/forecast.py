"""Predict both fresh emissions on each continuous prepared bank."""
from pathlib import Path
from runpy import run_path
import json
import sys

HERE = Path(__file__).resolve().parent
F = run_path(str(HERE.parent/"forecast.py"))
PAIRS = ((7,20), (20,7), (7,52), (52,7))


def make():
    p = F["PROFILE"]
    start, hands, roster, sink, _ = p["PRIOR"]["input_opening"]()
    pay = p["PRIOR"]["OLD"]["after_purchase"]
    trace = p["PRIOR"]["BASE"]["BASE"]["local_route"]
    result = {}
    for case in F["CASES"]:
        _,s,h = p["settle"](case[:4],start,hands,roster,sink)
        if case[4]:
            _,_,s,h = pay(27,case[4],s,h,roster,sink)
        panels = {}
        for first,second in PAIRS:
            route = trace(first,roster,sink,s,h)
            _,_,after,ready = pay(first,1,s,h,roster,sink)
            panels[f"{first}/{second}"] = [route,trace(second,roster,sink,after,ready)]
        result[F["FLIGHTS"]["label"](case)] = panels
    return result


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--freeze"]):
        raise SystemExit("Enable assertions. --freeze writes the forecast.")
    text=json.dumps(make(),separators=(",",":"))+"\n"
    path=HERE/"forecast.json"
    if sys.argv[1:]:
        with path.open("x") as f:
            f.write(text)
    assert path.read_text()==text
    print("Twelve chronological pairs of free routes on unreset banks.")
