"""Forecast eleven pulse pairs from the contacts previously enrolled at q97."""
from pathlib import Path
from runpy import run_path
import json
import sys

HERE = Path(__file__).resolve().parent
F = run_path(str(HERE.parents[1] / "forecast.py"))
CASES = F["CASES"]
EMITTERS = (7, 20)
RECEIVER = 18
REGISTERED_PAIRS = 11
TOTAL_PAIRS = 64


def incoming(route):
    return route[route.index(RECEIVER) - 1] if RECEIVER in route else None


def make():
    p = F["PROFILE"]
    stock, hands, roster, sink, _ = p["PRIOR"]["input_opening"]()
    pay = p["PRIOR"]["OLD"]["after_purchase"]
    trace = p["PRIOR"]["BASE"]["BASE"]["local_route"]
    results = {}
    for case in CASES:
        _, s, h = p["settle"](case[:4], stock, hands, roster, sink)
        if case[4]:
            _, _, s, h = pay(27, case[4], s, h, roster, sink)
        pairs = []
        for _ in range(REGISTERED_PAIRS):
            pair = []
            for v in EMITTERS:
                pair.append(incoming(trace(v, roster, sink, s, h)))
                _, _, s, h = pay(v, 1, s, h, roster, sink)
            pairs.append(pair)
        results[F["FLIGHTS"]["label"](case)] = pairs
    left, right, control = results.values()
    assert left == control and left[0] == [7, 9] and right[0] == [35, 9]
    assert left[3] == right[3] == [7, 9]
    return results


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--freeze"]):
        raise SystemExit("Enable assertions. --freeze writes the forecast once.")
    raw = json.dumps(make(), indent=2) + "\n"
    path = HERE / "forecast.json"
    if sys.argv[1:]:
        with path.open("x") as out:
            out.write(raw)
    assert path.read_text() == raw
    print("Eleven consecutive pairs forecast in each of three panels.")
