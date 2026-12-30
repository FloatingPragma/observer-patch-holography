"""Forecast independent work-meter purchases from prior local bids and the signed opening."""
from collections import Counter, deque
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
P = run_path(str(HERE.parent/"forecast.py"))
F = P["F"]
SITES = (5, 12, 25, 7, 18, 35, 52)
BIDS = (6, 12, 24)


def counts(home, dose, opening, hands, doors, sink):
    stock, phase = opening.copy(), hands.copy()
    stock[home] += dose
    queue = deque([home])
    issues = Counter()
    while queue:
        u = queue.popleft()
        while stock[u] > 1:
            door = phase[u]
            v = doors[u][0][door]
            phase[u] = (door+1)%3
            stock[u] -= 1
            issues[u] += 1
            if v != sink:
                stock[v] += 1
                if stock[v] == 2:
                    queue.append(v)
    return issues


def make():
    data, roster, stock, hands, old, _ = P["inputs"]()
    out = {}
    for q in P["DOSES"]:
        s, h, _ = F["prepare"](q, data, roster, stock, hands)
        F["update"](s,h,old["books"][str(q)]["flights"]["0"],{0:1})
        # No signed preparation book touches 388. Its surveyed contact layer lies
        # outside the prepared filled region. Repeat its actual bid on both openings.
        assert 388 not in s
        s[388] = 0
        assert 388 not in h
        bins = {}
        for n in BIDS:
            local = {u:counts(u,n,s,h,roster,data["sink"]) for u in SITES}
            bins[str(n)] = {str(v): local[5][5]+local[v][v]-local[v][5]-local[5][v] for v in SITES}
        out[str(q)] = bins
    return out


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--freeze"]):
        raise SystemExit("Enable assertions. Use --freeze only to create the archive.")
    predictions = make()
    raw = json.dumps(predictions,indent=2,sort_keys=True)+"\n"
    dest = HERE/"forecast.json"
    if sys.argv[1:]:
        with dest.open("x") as out:
            out.write(raw)
    assert dest.read_text() == raw
    for q,bins in predictions.items():
        for k,row in bins.items():
            print(q,k,[row[str(u)] for u in SITES])
