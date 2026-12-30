"""Forecast an ordinary source interrogation using prior signed records and opening bids."""

from collections import Counter
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
P = run_path(str(HERE.parent / "protocol.py"))
BASE = P["BASE"]["BASE"]
FREE = P["BASE"]["FREE"]
BUDGETS = (95, 97, 98, 100)
WEAK = "18/1/1"


def calibration():
    data = BASE["load_file"](HERE.parent / "books.json.gz")
    training = BASE["load_file"](FREE / "training.json.gz")["202/1477"]
    offices = {int(u): row for u, row in (training["roster"] | data["roster"]).items()}
    stock, hand = BASE["starting_survey"]({"bids": training["bids"] | data["bids"]}, offices, data["sink"])
    # Site 376 has no previous bid. The declared five filled layers and its
    # surveyed depth predict a two-unit first-issue price for independent testing.
    contacts = BASE["load_file"](FREE / "contacts.json.gz")["202/1477"]
    depth = P["FREE_READ"]["ranges"](0, {int(u): row for u,row in contacts.items()}, data["sink"])
    assert depth[376] == 12 and 376 not in stock
    stock[376] = 0
    return data, offices, stock, hand


def update(stock, hand, books, funding):
    for u, n in funding.items():
        stock[u] += n
    for key, tape in books.items():
        u = int(key)
        for op in bytes.fromhex(tape):
            if op < 3:
                assert op == hand[u]
                hand[u] = (hand[u]+1) % 3
                stock[u] -= 1
            else:
                stock[u] += 1
    assert set(stock.values()) <= {0,1}


def receipt_of_interest(panel, offices):
    def local(key):
        return bytes.fromhex(panel["source"][str(key)])
    issued = sum(op < 3 for op in local(5))
    received = len(local(5)) - issued
    def events(home, code):
        n = 0
        for index, op in enumerate(local(home), 1):
            n += op >= 3
            if op == code:
                yield index, n
    sends = list(events(7, offices[7][0].index(18)))
    arrives = list(events(18, 3+offices[18][1].index(7)))
    assert len(sends) == len(arrives)
    return {"source_counts": [issued, received], "ticket_7_to_18_27":
            [sends[26], arrives[26]] if len(sends) >= 27 else None}


def prepare(budget, data, offices, stock, hand):
    stock, hand = stock.copy(), hand.copy()
    panel = data["panels"][str(budget)]
    weak = panel["trials"][WEAK]
    for books, funding in ((panel["source"], {5:budget}), (weak["books"], {9:1,18:1})):
        assert "376" not in books
        update(stock, hand, books, funding)
    return stock, hand, receipt_of_interest(panel, offices)


def make():
    data, offices, original, hands = calibration()
    stocks, guesses = {}, {}
    for q in BUDGETS:
        s, h, readings = prepare(q, data, offices, original, hands)
        stocks[q] = s.copy()
        assert readings["source_counts"][0] - readings["source_counts"][1] == q
        for funded in ((False,True) if q == 97 else (False,)):
            stock = s.copy()
            if funded:
                assert stock[317] == 0
                stock[317] = 1
            key = str(q) + ("+317" if funded else "")
            runs = {}
            for u in (0,18):
                path = BASE["local_route"](u, offices, data["sink"], stock, h)
                runs[str(u)] = path
            guesses[key] = {"readings":readings, "prices":{str(u):2-stock[u] for u in (5,317,376)},
                            "paths":runs}
    assert {u for u in stocks[97] if stocks[97][u] != stocks[98][u]} == {317}
    return guesses


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    guesses = make()
    path = HERE / "forecast.json"
    raw = json.dumps(guesses, sort_keys=True, indent=2)+"\n"
    if sys.argv[1:] == ["--freeze"]:
        with path.open("x") as handle: handle.write(raw)
    assert path.read_text() == raw
    for key, item in guesses.items():
        walks = item["paths"]
        print(key, item["prices"], [(u,len(w)-1,w[-1],w.count(18),w.count(35)) for u,w in walks.items()])
