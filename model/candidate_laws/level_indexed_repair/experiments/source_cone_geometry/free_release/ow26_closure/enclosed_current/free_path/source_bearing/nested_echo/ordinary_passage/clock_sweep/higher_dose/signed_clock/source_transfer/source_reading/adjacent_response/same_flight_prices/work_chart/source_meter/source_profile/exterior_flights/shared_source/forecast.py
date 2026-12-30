"""Freeze the third probe route using the earlier signed calibration."""
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
P = run_path(str(HERE.parent / "forecast.py"))["P"]
HOMES = (5, 12, 25)
CASES = ((1, 2, 4), (2, 4, 1), (4, 1, 2), (1, 4, 2), (4, 2, 1), (2, 1, 4))
WORDS = {
    18: ("030103020400", "03010302040005010302"),
    108: ("03040001", "04000301"),
}


def forecast():
    stock, hands, contacts, sink, _ = P["PRIOR"]["input_opening"]()
    route = P["PRIOR"]["BASE"]["BASE"]["local_route"]
    rows = []
    for amounts in CASES:
        _, opened, turns = P["settle"]((*amounts, 0), stock, hands, contacts, sink)
        path = route(27, contacts, sink, opened, turns)
        step = next(i for i, v in enumerate(path[1:], 1) if v in (*HOMES, 67))
        rows.append(dict(amounts=amounts, path=path, step=step, stop=path[step]))
    assert [r["stop"] for r in rows] == [5, 67, 12, 12, 12, 12]
    assert [r["step"] for r in rows] == [12, 2, 1, 1, 1, 1]
    return rows


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--freeze"]):
        raise SystemExit("Enable assertions. Use --freeze once to register the forecast.")
    raw = json.dumps(forecast(), indent=2) + "\n"
    destination = HERE / "forecast.json"
    if sys.argv[1:]:
        with destination.open("x") as stream:
            stream.write(raw)
    assert destination.read_text() == raw
    print("Six complete probe forecasts from the existing calibration.")
