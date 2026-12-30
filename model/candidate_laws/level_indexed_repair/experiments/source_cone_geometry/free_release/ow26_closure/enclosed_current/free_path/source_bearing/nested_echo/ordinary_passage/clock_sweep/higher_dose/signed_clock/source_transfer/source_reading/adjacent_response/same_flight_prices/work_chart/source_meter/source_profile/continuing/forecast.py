"""Forecast the surveyed prefix and report exactly where the enrolled opening stops."""
from pathlib import Path
from runpy import run_path
import json
import sys

HERE = Path(__file__).resolve().parent
F = run_path(str(HERE.parent / "forecast.py"))
A = run_path(str(HERE / "survey.py"))
LOADS = run_path(str(HERE / "protocol.py"))["LOADS"]
SITES = F["HOMES"]


def make():
    s, h, roster, sink, _ = F["PRIOR"]["input_opening"]()
    rows = []
    stage = None

    def spend(load):
        nonlocal s, h
        old = h
        paid, s, h = F["settle"](load, s, h, roster, sink)
        returns = {u:0 for u in SITES}
        for v in F["OUTSIDE"]:
            turns, tail = divmod(paid[v], 3)
            for i in range(3):
                u = roster[v][0][(old[v]+i)%3]
                if u in returns:
                    returns[u] += turns + (i < tail)
        return returns

    def inquire(label, buyer):
        exit_home = F["first_exit"](buyer, h, roster)
        load = tuple(int(u == buyer) for u in (*SITES,35))
        returns = spend(load)
        rows.append([stage,label,buyer,exit_home,[returns[u] for u in SITES]])
        return exit_home, returns

    def survey():
        choices = A["initial"]()
        while len(choices)>1:
            buyer = A["choose"](choices)
            v, returns = inquire("query",buyer)
            choices = A["observe"](choices,buyer,v,returns)

    stage = -1
    try:
        survey()
        for stage, load in enumerate(LOADS):
            spend(load)
            survey()
            inquire("test", SITES[stage%3])
    except KeyError as exc:
        # A receipt at an unenrolled site or its first unsurveyed outgoing door
        # prevents a numerical forecast for the rest of this continuous bank.
        return {"readings": rows, "first_unpriced": int(exc.args[0]), "stage": stage}
    return {"readings": rows, "first_unpriced": None, "stage": None}


if __name__=="__main__":
    if not __debug__ or sys.argv[1:] not in ([],["--freeze"]):
        raise SystemExit("Enable assertions. --freeze creates the forecast.")
    out = make()
    raw = json.dumps(out,indent=2)+"\n"
    path = HERE/"forecast.json"
    if sys.argv[1:]:
        with path.open("x") as file:
            file.write(raw)
    assert path.read_text()==raw
    print(len(out["readings"]),"advance numerical forecasts; missing site and zero-based stage",
          out["first_unpriced"],out["stage"])
