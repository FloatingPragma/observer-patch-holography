"""Read the paid histories without the service, masks from later visits or work indices."""

from collections import Counter
from itertools import product
import gzip
from hashlib import sha256
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
if __package__:
    from ..compare import calibrate, links
else:
    sys.path.insert(0, str(HERE.parent))
    from compare import calibrate, links


def calibration(chart, shot):
    books = {}
    for h, row in chart.items():
        events = []
        for b in bytes.fromhex(shot["calibration"]["words"][str(h)]):
            door = b & 7
            assert door < 6
            peer = row["near" if door < 3 else "priority"][door % 3]
            events.append((door < 3, peer if peer in chart else None))
        # A book starting with issues has a final turn delivered
        # beyond the other end's second intake.
        if events[0][0]:
            assert all(x[0] for x in events[-3:]) and not events[-4][0]
            del events[-3:]
        books[h] = events
    g, _, _ = links(books, 0, False)
    wires = {(h, i) for h, row in chart.items() for i in row["near"] if i in chart}
    basis = calibrate(g, limit=2)
    assert len(basis) == len(wires) - len(books)
    return wires


def verify(book, chart, arm):
    sites = {int(h): site for h, site in book["sites"].items()}
    assert set(sites) <= chart.keys()
    tapes = {h: iter(bytes.fromhex(d["words"])) for h, d in sites.items()}
    stock = {h: d["stock"] for h, d in sites.items()}
    mask = {h: d["mask"] for h, d in sites.items()}
    turns = {h: d["hand"] for h, d in sites.items()}
    vacant = arm == "vacant"
    payer = 3 if vacant else 18
    assert {h for h, v in stock.items() if not v} == (
        {7} if vacant else {7, 9, 35} | ({16} if arm == "full" else set())
    )
    assert stock[payer] == {"vacant": 2, "short": 4, "full": 5}[arm]
    assert all(v in (0, 1) for h, v in stock.items() if h != payer)
    paid = []
    while True:
        senders = [h for h, n in stock.items() if n > 1]
        if not senders:
            break
        # A unique enabled payer means that the chain is readable from
        # local debits and credits alone, including the opening turn.
        h, = senders
        w = next(tapes[h])
        assert w % 8 == turns[h] and w // 8 == mask[h]
        k = chart[h]["near"][turns[h]]
        turns[h] = (turns[h] + 1) % 3
        v = next(tapes[k])
        assert v % 8 == 3 + chart[k]["priority"].index(h) and v // 8 == w // 8
        mask[k] |= mask[h]
        stock[h] -= 1
        stock[k] += 1
        paid.append((h, k, v // 8))
        if h == 7 and k == 0:
            assert stock[7] == 1
    assert all(next(it, None) is None for it in tapes.values())
    assert all(n == 1 for n in stock.values())
    return paid


def foreign(book, h):
    return [entry["latestForeignCredit"] for entry in book["journals"][str(h)]
            if entry["kind"] == "credit"]


def read(chart, shot, tagged, muted):
    wires = calibration(chart, shot)
    full, blank, short = [verify(shot[k], chart, k) for k in ("full", "vacant", "short")]
    assert full[:3] == short == [(18, 7, 0), (18, 35, 0), (18, 9, 0)]
    assert full[3:5] == [(18, 7, 0), (7, 0, 0)]
    assert blank[0] == (3, 0, 0) and blank[1:] == full[5:-1]
    assert all((h, k) in wires for h, k, _ in full)
    assert [(h, k) for h, k, w in full if h == 7 or k == 7] == [
        (18, 7), (18, 7), (7, 0), (0, 7), (7, 16)
    ]
    assert full[-2][:2] == (0, 7) and full[-1][:2] == (7, 16)
    route = [0] + [k for h, k, _ in full[5:-2]]
    assert route[:3] == [0, 5, 12] and route[-5:] == [12, 5, 14, 5, 0]
    n = route.count(12)
    assert n == shot["ticks"]
    x = n == 3 and shot["via42"]
    y = n >= 2 and shot["via46"]
    assert (42 in route, 46 in route) == (x, y)
    assert len(route) - 1 == 6 + 2 * (n - 1) + 2 * (x + y)
    assert shot["full"]["journals"]["5"] == shot["vacant"]["journals"]["5"]
    for arm in ("full", "vacant"):
        assert foreign(shot[arm], 0) == [0, 3]
        assert foreign(shot[arm], 5) == [1, 1, 1]
    for arm in ("short", "vacant"):
        assert len(shot[arm]["journals"]["16"]) == 1
    opening, task = shot["full"]["journals"]["16"]
    assert opening["stock"] == 0 and task["kind"] == "credit"
    value = task["packetLabels"]
    assert value == full[-1][2] == (2 * x + 16 * (y and not muted) if tagged else 0)
    return n, value, len(route) - 1

def check():
    raw = gzip.decompress((HERE / "books.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == "f0f28a7c079bb0ed3888049082fb5ec2c136852ba8e8c3a410e4045ff4bc893e"
    panels = json.loads(raw)
    assert len(panels) == 6
    assert {(p["reverse"], p["placement"], p["mute"]) for p in panels} == {
        (r, placement, mute)
        for r in (False, True) for placement, mute in ((1, False), (709606, False), (709606, True))
    }
    counts = Counter()
    for panel in panels:
        tagged = panel["placement"] == 709606
        muted = panel["mute"]
        chart = {int(h): row for h, row in panel["roster"].items()}
        if tagged:
            assert panel["sources"] == [296, 42, 2992, 5030, 46]
        observed, books = {}, {}
        for shot in panel["shots"]:
            n, mask, length = read(chart, shot, tagged, muted)
            key = n, shot["via46"], shot["via42"]
            observed[key] = (mask, length)
            books[key] = shot["full"]["journals"]
            counts["free"] += 1
        assert set(observed) == set(product((1, 2, 3), (False, True), (False, True)))
        assert books[2, True, False] == books[3, True, False]
        assert len({observed[k][1] for k in observed}) == 5
        assert observed[2, True, False][1] == observed[3, False, False][1] == 10
        assert [observed[n, True, True][0] for n in (1, 2, 3)] == (
            [0, 0 if muted else 16, 18 - 16 * muted] if tagged else [0, 0, 0]
        )
        counts["tied_pairs"] += 1
    return counts


if __name__ == "__main__":
    print(check())
