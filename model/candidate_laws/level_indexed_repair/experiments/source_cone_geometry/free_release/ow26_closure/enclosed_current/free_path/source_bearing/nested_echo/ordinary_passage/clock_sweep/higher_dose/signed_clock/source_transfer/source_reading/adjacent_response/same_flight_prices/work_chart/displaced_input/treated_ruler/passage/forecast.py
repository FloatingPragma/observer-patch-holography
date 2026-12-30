"""Marginal directed prices of an extra work bid on a passing one-unit release."""
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
T = run_path(str(HERE.parent / "forecast.py"))
S, D = T["S"], T["D"]
ARMS = {"away": ({9: 3, 35: 3}, [18, 35, 18]),
        "toward": ({7: 4, 9: 1, 35: 1}, [18, 7, 0])}


def make():
    stock, phase, roster, sink, _ = S["opening"]()
    # Previous paired vacancy reading at 194 and its two actual terminal receipts.
    prev = D["BASE"]["load_file"](HERE.parent / "books.json.gz")
    assert all(arm["vacancy"] == {} for arm in prev["arms"].values())
    stock[194] = 0
    result = {}
    for arm, (grants, route) in ARMS.items():
        _, s, h = D["settle"](grants, stock, phase, roster, sink)
        flight = prev["arms"][arm]["grant_at_18"]
        # Read the natural release to its end; there are no subsequent price books in the inputs.
        S["P"]["F"]["update"](s, h, flight, {18: 1})
        sites = sorted({5, *route})
        group = {}
        for n in D["BIDS"]:
            issues, edges = {}, {}
            for u in sites:
                paid, _, _ = D["settle"]({u: n}, s, h, roster, sink)
                edges[str(u)] = [[v, w, k] for (v, w), k in sorted(paid.items())]
                issues[u] = {v: sum(paid[v, w] for w in roster[v][0]) for v in sites}
            radial = [issues[5][5]+issues[v][v]-issues[5][v]-issues[v][5] for v in route]
            group[str(n)] = {"edges": edges, "radial_numerators": radial}
        result[arm] = {"route": route, "sites": sites, "bids": group}
    return {"arms": result}


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--freeze"]):
        raise SystemExit("Enable assertions. --freeze writes a new prospective forecast.")
    result = make()
    text = json.dumps(result, sort_keys=True, separators=(",", ":"))+"\n"
    path = HERE/"forecast.json"
    if sys.argv[1:]:
        with path.open("x") as output:
            output.write(text)
    assert path.read_text() == text
    for arm, row in result["arms"].items():
        print(arm, [(n, p["radial_numerators"]) for n,p in row["bids"].items()])
