"""Score every three-pulse window and the matched native capture/omission bills."""

from collections import Counter, defaultdict
from fractions import Fraction as F
import gzip
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
R, INLETS = 3432, (3249, 3251)


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def score():
    archive = load(HERE / "books.json.gz")
    assert (archive["level"],archive["seed"],archive["stock"],archive["placement"]) == (202,1480,4,1)
    pages = {int(u): b for u,b in archive["pages"].items()}
    ids = {b["address"]: u for u,b in pages.items()}
    sent, received = defaultdict(list), defaultdict(list)
    for u, page in pages.items():
        c = d = upstream = 0
        stock = 4
        hand = page["hand"]
        for w in bytes.fromhex(page["words"]):
            k = w % 8
            if k < 3:
                v = page["doors"][k]
                assert k == hand and stock > 1
                d += 1
                sent[u,v].append((w,d,c,upstream))
                hand = (k+1)%3
                stock -= 1
            else:
                assert k < 6
                v = page["priority"][k-3]
                c += 1
                upstream += int(v != R)
                received[v,u].append((w,d,c,upstream))
                stock += 1
        assert stock == 1
    for u in (*INLETS,R):
        for v in pages[u]["doors"]:
            assert v in pages
            for a,b in ((u,v),(v,u)):
                assert [t[0]>>3 for t in sent[a,b]] == [t[0]>>3 for t in received[a,b]]
    books = {int(c):value for c,value in archive["prices"].items()}
    targets = {1380}
    contrasts = {}
    for u in INLETS:
        pulses = sent[u,R]
        deposits = received[u,R]
        assert len(pulses) == {3249:469,3251:480}[u]
        # Full enrolment: a predictor dates the third pulse from the first
        # two, retaining every irregular return in its confusion counts.
        gaps = [b[3]-a[3] for a,b in zip(pulses,pulses[1:])]
        pairs = list(zip(gaps,gaps[1:]))
        assert len(pairs) == len(pulses)-2
        repeats = Counter(pairs)
        for period in (2,3):
            chosen = pairs.index((period,period))
            actual = pulses[chosen:chosen+3]
            receiver_dates = [t[2] for t in deposits[chosen:chosen+3]]
            targets.update(receiver_dates)
            assert all(b[2]-a[2] == period+1 for a,b in zip(actual,actual[1:]))
            contrasts[u,period] = receiver_dates
            predicted = sum(1 for x,_ in pairs if x==period)
            print(u, "upstream period", period, "clock", [t[3] for t in actual],
                  "full payer credits", [t[2] for t in actual], "3432 credits", receiver_dates,
                  "correct next predictions / all", repeats[period,period], "/", predicted)
        assert any(a != b for a,b in pairs)
    assert set(books) == targets and len(targets) == 13
    def check_ticket(t):
        u,v,w,r,d,c = t
        u,v = ids[u],ids[v]
        assert w % 8 < 3 and pages[u]["doors"][w%8] == v
        assert r % 8 >= 3 and pages[v]["priority"][r%8-3] == u
        assert w >> 3 == r >> 3 and d > 0 and c > 0
        return u,v

    savings = {}
    for c, row in books.items():
        u = row["inlet"]
        issued, got = sent[u,R], received[u,R]
        index = next(i for i,t in enumerate(got) if t[2]==c)
        w,d,source_clock,_ = issued[index]
        r,receiver_debit,_,_ = got[index]
        assert row["paid"] == [pages[u]["address"],pages[R]["address"],w,r,d,c]
        assert (row["sourceCredit"],row["receiverDebit"]) == (source_clock,receiver_debit)
        for ticket in row["prefix"]:
            payer, peer = check_ticket(ticket)
            assert (ticket[2], ticket[4]) in [(q[0],q[1]) for q in sent[payer,peer]]
            if peer == R:
                assert ticket[5] < c
        bill_sizes = []
        for label, included in (("missed",0),("captured",1)):
            bill = row[label]
            assert bill["rejected"] and bill["closingStock"] == 1
            stock = 4 + c - 1 - receiver_debit + included
            for i,ticket in enumerate(bill["tickets"],1):
                payer,peer = check_ticket(ticket)
                assert payer == R and stock > 1
                assert ticket[4] == receiver_debit + i
                assert ticket[2] % 8 == (pages[R]["hand"] + ticket[4] - 1) % 3
                stock -= 1
            assert stock == 1
            bill_sizes.append(len(bill["tickets"]))
        savings[c] = bill_sizes[1] - bill_sizes[0]
    assert set(savings.values()) == {1}
    track = load(HERE.parents[5] / "propagation/ordinary_front/single_issue/unprepared/seeds202.json.gz")["1480"]["lastWalk"]
    assert books[1380]["paid"] == track[348]
    for u in INLETS:
        for p in (2,3):
            dates = contrasts[u,p]
            assert sum(savings[c] for c in dates) == 3
            first, last = dates[0], dates[-1]
            # Account for work on the actual uninterrupted train as well.
            # The start and end affordable-job readings come from the paid
            # forks just before its first and just after its last receipt.
            issued = books[last]["receiverDebit"] - books[first]["receiverDebit"]
            start = len(books[first]["missed"]["tickets"])
            end = len(books[last]["captured"]["tickets"])
            other = sum(first <= t[2] <= last for v in pages[R]["doors"] if v != u for t in received[v,R])
            assert issued + end - start - other == 3
            print(u, "period", p, "uninterrupted jobs, start, end, other deposits:", issued,start,end,other)
    for low,high,expected in ((F(1,3),F(1,2),F(1,5)), (F(1,4),F(1,3),F(1,7))):
        k = 2/(low+high)
        assert 1-k*low == k*high-1 == expected
    print("13 paired capture/omission bills: one extra paid job in every trial, including original credit 1380.")
    print("Best proportional-fit residual per pulse: 1/5 using upstream receipts; 1/7 using all payer credits.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    score()
