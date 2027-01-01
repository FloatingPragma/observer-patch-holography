"""Which of two leaf intervals contains the other? Use the two neighbours' marks."""
from collections import Counter, defaultdict
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
BASE = run_path(str(HERE.parent / "two_returns.py"))
DIGEST = "1812d679dd011b4345739994ba6728dcec292bcc67f46362cd691c43881d980c"
PLANS = {"early": {2: 40}, "split": {2: 20, 102: 20}, "late": {35: 40}}
EXPECTED = {
    662994: {"early": (27, 8, 81, 29), "split": (27, 8, 75, 35), "late": (18, 11, 81, 32)},
    1728332: {"early": (25, 8, 82, 29), "split": (25, 8, 73, 35), "late": (19, 11, 79, 32)},
}


def settle(sites, chart, plan, run):
    """Rebuild the whole payment record independently of the stored marks."""
    p, h, d, s, x, f, y = sites
    stock = Counter({u: 321 if u in (p, h, d) else 1 for u in sites})
    hand = Counter()
    logs = defaultdict(bytearray)
    contact = lane = idle = 0
    paid = []
    while idle < 2:
        pending = defaultdict(list)
        changed = False
        for u in list(stock):
            if u == -1 or u % 2 != lane:
                continue
            for _ in range(min(3, stock[u]-1)):
                changed = True
                c = hand[u]
                hand[u] = (c+1) % 3
                stock[u] -= 1
                logs[u].append(c)
                v = chart[u][0][c]
                if v == -1:
                    stock[v] += 1
                else:
                    assert v % 2 != lane
                    pending[v].append(chart[v][1].index(u))
        for v, slots in pending.items():
            assert len(slots) == len(set(slots))
            for k in sorted(slots):
                stock[v] += 1
                logs[v].append(k+3)
                contact += int(v == p and chart[v][1][k] == h)
        if lane == 1 and contact in plan:
            stock[f] += plan[contact]
            paid.append(contact)
        lane = 1-lane
        idle = 0 if changed else idle+1
    assert paid == sorted(plan) and sum(plan.values()) == 40
    assert {str(u): w.hex() for u, w in logs.items()} == run["words"]
    assert stock[-1] == run["loss"] and max(n for u, n in stock.items() if u >= 0) == 1
    return logs


def read(sites, chart, lab, tag):
    p, h, d, s, x, f, y = sites
    books = settle(sites, chart, PLANS[tag], lab["runs"][tag])
    # Every path between the leaves needs at least four payments.
    for source, target in ((x, y), (y, x)):
        reached = {source}
        for _ in range(3):
            reached |= {v for u in reached if u in chart for v in chart[u][0] if v >= 0}
        assert target not in reached
    sent, receipts = BASE["match"](chart, books)
    latest, incoming, _ = BASE["project"](books, sent, (x, y))
    # Compare every native mark with all paths through all registered books.
    for u, source, label, index in ((s, y, "ys", 1), (f, x, "xf", 0)):
        ranks = [0]
        for c in books[source]:
            ranks.append(ranks[-1] + int(c >= 3))
        assert lab[label][tag] == [ranks[latest[u, i][index]] for i in receipts[u]]

    def mark(u, n, payer, label):
        # The last mark at the actual payer before its directed issue.
        v, j = incoming[u, receipts[u][n-1]]
        assert v == payer
        rank = sum(i < j for i in receipts[v])
        assert rank
        return lab[label][tag][rank-1]

    row = (mark(x, 11, s, "ys"), mark(y, 24, f, "xf"),
           mark(x, 35, s, "ys"), mark(y, 79, f, "xf"))
    assert row == EXPECTED[p][tag]
    a, b, c, e = row
    if tag == "split":
        assert a >= 24 and e >= 35
    if tag == "late":
        assert b >= 11 and c >= 79
    if tag == "early":
        assert a >= 24 and c >= 79
        assert latest[y, receipts[y][78]][0] >= receipts[x][10]
    contacts = [i for i in receipts[p] if incoming[p, i][0] == h]
    assert all(latest[p, contacts[99]][k] >= receipts[u][n-1]
               for k, (u, n) in enumerate(((x, 35), (y, 79))))
    return (bytes(books[x]), bytes(books[y])), len(sent)


def check():
    raw = decompress((HERE / "books.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == DIGEST
    totals = {}
    for lab in json.loads(raw):
        sites = lab["sites"]
        p = sites[0]
        chart = {int(k): v for k, v in lab["chart"].items()}
        rows = [read(sites, chart, lab, tag) for tag in PLANS]
        assert rows[0] == rows[1] == rows[2]
        words, count = rows[0]
        assert tuple(map(len, words)) == (284, 586)
        totals[p] = count
    assert set(totals) == set(EXPECTED)
    return totals


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(check())
