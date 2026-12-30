"""Predict two independently purchased journeys from the published single-grant survey."""

from collections import Counter, defaultdict
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
FREE = HERE.parents[2]
BASE = run_path(str(FREE / "predict.py"))


def survey():
    load = BASE["load_file"]
    key = "202/1477"
    panel = load(FREE / "training.json.gz")[key]
    before = load(FREE.parent / "books.json.gz")[key]
    sides = load(FREE.parent / "projected/neighbours.json.gz")[key]
    sink = before["sink"]
    roster = {int(u): v for u, v in panel["roster"].items()}
    stock, hand = BASE["starting_survey"](panel, roster, sink)
    source = BASE["source_pages"](before, sides, 5, 96)
    edges, outgoing = BASE["tickets"](source, roster, sink)
    incoming = Counter()
    for (_, dest), count in edges.items():
        incoming[dest] += count
    stock = {
        u: n + 96 * (u == 5) + incoming[u] - outgoing[u] for u, n in stock.items()
    }
    assert set(stock.values()) <= {0, 1}
    hand = {u: (k + outgoing[u]) % 3 for u, k in hand.items()}
    original = BASE["local_route"](9, roster, sink, stock, hand)
    return stock, hand, roster, sink, original


# (grant site, local trigger word after funding home 9). A blank has no second grant.
ARMS = {"blank": None, "early": (35, [3]), "passage": (35, [3, 2]),
        "late": (18, [4, 1, 5, 2])}


def forecast(arm):
    stock, hand, roster, sink, _ = survey()
    pages = defaultdict(list)
    ready = {9}
    assert stock[9] == 1
    stock[9] += 1
    trigger = ARMS[arm]
    lane = 9 % 2
    while ready:
        receipts = []
        for u in sorted(ready.copy()):
            if u % 2 != lane:
                continue
            ready.remove(u)
            for _ in range(stock[u] - 1):
                door = hand[u]
                dest = roster[u][0][door]
                assert dest != sink
                pages[u].append(door)
                receipts.append((dest, roster[dest][1].index(u)))
                hand[u] = (door + 1) % 3
                stock[u] -= 1
        for dest, rank in sorted(receipts):
            pages[dest].append(3 + rank)
            stock[dest] += 1
            if stock[dest] > 1:
                ready.add(dest)
        if trigger and pages[trigger[0]] == trigger[1]:
            home = trigger[0]
            stock[home] += 1
            if stock[home] > 1:
                ready.add(home)
            trigger = None
        lane = 1 - lane
    assert trigger is None and max(stock.values()) <= 1
    return {str(u): bytes(tape).hex() for u, tape in pages.items() if tape}


if __name__ == "__main__":
    import json
    import sys

    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record writes the new forecast.")
    text = json.dumps({arm: forecast(arm) for arm in ARMS}, sort_keys=True, indent=2) + "\n"
    path = HERE / "forecast.json"
    if sys.argv[1:]:
        with path.open("x") as file:
            file.write(text)
    assert path.read_text() == text
    print("Reproduced the four advance forecasts of signed payments and receipts.")
