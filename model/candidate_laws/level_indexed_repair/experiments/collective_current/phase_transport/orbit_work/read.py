"""Independently price the 84 witnessed jobs and read the four registered clocks."""
from collections import Counter, defaultdict
from pathlib import Path
from runpy import run_path
import gzip
import json

HERE = Path(__file__).resolve().parent
HALF = HERE.parent / "half_rate"
PHASE = run_path(str(HALF / "read.py"))


def load(p):
    return json.loads(gzip.decompress(p.read_bytes()))


def tickets(books, chart):
    sent, got = Counter(), Counter()
    for k, word in books.items():
        u = int(k)
        for mark in bytes.fromhex(word):
            tag, op = divmod(mark, 8)
            assert op < 6
            if op < 3:
                sent[u, chart[k][0][op], tag] += 1
            else:
                got[chart[k][1][op-3], u, tag] += 1
    return sent, got


def purchase(jobs, cohort, chart, starting=None):
    sent, got = tickets(jobs["books"], chart)
    assert sent == got and sum(sent.values()) == 84
    prices = []
    projected = defaultdict(list)
    for u, bids in zip(cohort, jobs["bids"], strict=True):
        # Refusals are native return code 8; each admits just one grant and
        # immediately pays the same turn. Earlier budget is exhausted first.
        assert len(bids) == 12 and all(b in (0,1) for b in bids)
        assert bids == sorted(bids) and (any(bids) or starting is not None)
        outgoing = [v%8 for v in bytes.fromhex(jobs["books"][str(u)]) if v%8 < 3]
        assert len(outgoing) == 12 and outgoing == [(outgoing[0]+i)%3 for i in range(12)]
        assert all(sum(n for (a,b,_),n in sent.items() if a==u and b==v) == 4 for v in chart[str(u)][0])
        for d in outgoing:
            v = chart[str(u)][0][d]
            projected[u].append(d)
            projected[v].append(3 + chart[str(v)][1].index(u))
        prices.append(sum(bids))
    assert dict(projected) == {int(u): [w%8 for w in bytes.fromhex(raw)] for u,raw in jobs["books"].items()}
    end = [1 + 4*sum(v in cohort[i+1:] for v in chart[str(u)][0]) for i,u in enumerate(cohort)]
    if starting is not None:
        for i,u in enumerate(cohort):
            local_degree = sum(v in cohort for v in chart[str(u)][0])
            assert starting[i] + prices[i] + 4*local_degree - 12 == starting[i]
            assert prices[i] == 12 - 4*local_degree
        assert sum(n for (u,v,_),n in sent.items() if v not in cohort) == sum(prices) == 28
    return tuple(prices), tuple(end)


def bits_at(level, arm, reverse, free):
    raw = free[f"{level}/0/0/{reverse}"][arm]
    numbers, roster = PHASE["LAB"]["layout"](level, 0)
    out = []
    for i, clock, other in PHASE["LAB"]["READERS"]:
        who = numbers[i]
        home, offset = roster[who]
        word = bytes.fromhex(raw["books"][str(who)])
        heading = PHASE["READ"]["decode"](home, offset, False, bytes(w%8 for w in word).hex())
        out.append(PHASE["read_clock"](heading, clock, other))
    return out, raw


def study():
    rows, free = load(HERE / "books.json.gz"), load(HALF / "books.json.gz")
    repeats = load(HERE / "restored.json.gz")
    assert repeats.keys() == rows.keys()
    measured, ends, boundary, controls, phase = {}, {}, {}, {}, {}
    for key,row in rows.items():
        level, rev, arm = key.split("/")
        level, rev = int(level), int(rev)
        clock = row["clock"]
        cohort = row["order"]
        site = cohort[0]
        chart = row["chart"]
        clock_slot = chart[str(site)][1].index(clock) + 3
        local_words = bytes.fromhex(row["caller"])
        allbits, released = bits_at(level, arm, rev, free)
        assert row["early"] == released["early"]
        early = sum(str(site) in t[:2] for t in row["early"])
        assert local_words[early:] == bytes.fromhex(released["books"][str(site)])
        assert len(cohort) == len(set(cohort)) == 7 and clock not in cohort
        expected_cuts = 2 if level == 5 else 4
        assert len(row["cuts"]) == len(repeats[key]) == expected_cuts
        for t,cut in enumerate(row["cuts"],1):
            k = (level,rev,arm,t)
            words = bytes.fromhex(cut["pages"][str(site)])
            assert local_words.startswith(words) and local_words[len(words)]%8 < 3
            assert sum(x%8 == clock_slot for x in words[early:]) == t
            sent, got = tickets(cut["pages"], chart)
            # Both endpoints of every orbit or boundary payment sign the same
            # event. Ignore events entirely outside the seven-station purchase.
            touch = lambda e: e[0] in cohort or e[1] in cohort
            assert {e:n for e,n in sent.items() if touch(e)} == {e:n for e,n in got.items() if touch(e)}
            flow = tuple(sum(n*((b==u)-(a==u)) for (a,b,_),n in sent.items() if touch((a,b))) for u in cohort)
            # Early phase selection stays wholly inside the charged tube.
            assert all(int(a) in cohort and int(b) in cohort for a,b,*_ in row["early"])
            boundary[k] = flow
            measured[k], ends[k] = purchase(cut["jobs"],cohort,chart)
            plus, end = purchase(repeats[key][t-1],cohort,chart,starting=ends[k])
            assert end == ends[k] and sum(plus) == 28
            # First purchase sends the same outward 28 as the repeat. Since
            # holdings are priced at the closing cut, this prices the opening.
            assert sum(ends[k]) + 28 - sum(measured[k]) == 13
            phase[k] = tuple(v[t-1] for v in allbits)
            if t == expected_cuts:
                controls[k], end = purchase(cut["extra"],cohort,chart)
                assert end == ends[k]
            else:
                assert cut["extra"] is None

    assert len(measured)==40 and len(set(ends.values()))==1 and len(controls)==12
    for k,price in measured.items():
        level,rev,arm,t = k
        blank = (level,rev,"blank",t)
        base = measured[blank]
        # Opening and terminal holdings agree across arms. Early jobs add no
        # outside grant. Per-block boundary receipts fix each changed price.
        assert sum(boundary[k]) == sum(boundary[blank])
        assert tuple(b+f0-f for b,f0,f in zip(base,boundary[blank],boundary[k],strict=True)) == price
        assert sum(price)==50 and price[0]==11-phase[k][0]
        if k in controls:
            assert controls[k] == (price[0]-1, *price[1:])
    # Secondary comparison, formulated after acquisition. Enrol four first
    # readings on Level 5, then use first A/F bits plus registered ordinal
    # to predict future local prices with no later science bit in the input.
    enrolled = {}
    for arm in ("blank","first","opposite","both"):
        k = (5,0,arm,1)
        a,_,_,f = phase[k]
        enrolled[a,f] = measured[k]
    assert len(enrolled)==4
    hits=0
    for k,price in measured.items():
        level,rev,arm,t = k
        if level==5 and t==1:
            continue
        first = phase[level,rev,arm,1]
        a, f = first[0],first[-1]
        # The two one-source openings have A=F on their first receipt;
        # both bits reverse on the next tick. Others are constant.
        if a==f and t%2==0:
            a,f = 1-a,1-f
        assert enrolled[a,f] == price
        hits+=1
    assert hits==36
    print(f"{len(measured)} baskets cost 50 grants; {len(controls)} extra-grant controls cost 49.")
    print("40 immediate repeats restore the seven holdings and doors; each costs 28 and exports 28.")
    print("Terminal tube holdings after the basket:",next(iter(ends.values())))
    print("Seven prices on the 4 Level 5 standards:",enrolled)
    print(f"36 held seven-price comparisons ({hits*7} bills) match the first-clock calibration.")
    return measured


if __name__=="__main__":
    assert __debug__
    study()
