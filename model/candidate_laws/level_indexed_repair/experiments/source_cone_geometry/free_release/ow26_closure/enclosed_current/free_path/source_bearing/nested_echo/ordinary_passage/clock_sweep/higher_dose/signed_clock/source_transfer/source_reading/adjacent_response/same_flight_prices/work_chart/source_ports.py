"""Compare the first source-induced ingress and the later probe's actual local ports."""
from collections import Counter, defaultdict
from itertools import combinations
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
RESPONSE = run_path(str(HERE.parents[1] / "forecast.py"))
F = RESPONSE["F"]
FIRST = {7:0, 18:7, 35:18, 52:33}
Q97 = {7:{0:47,16:26,18:16}, 18:{7:29,9:8,35:10},
       35:{18:15,52:10,56:6}, 52:{33:15,35:10,79:5}}


def visit(walk, pages, roster, home, previous, following):
    """Check the identified visit on its own two successive local entries."""
    indices = [i for i in range(1,len(walk)-1) if walk[i-1:i+2]==[previous,home,following]]
    assert len(indices)==1
    i = indices[0]
    # This home is neither launch nor terminal. Each earlier visit consumed exactly
    # one receipt then one issue, even if the grant later revisited that station.
    mark = 2*walk[:i].count(home)
    tape = bytes.fromhex(pages[str(home)])
    assert list(tape[mark:mark+2])==[3+roster[home][1].index(previous),roster[home][0].index(following)]
    return mark//2+1



def active_bids(data,roster):
    """Check repeated active admissions on copies cleared after the first inquiry from 0."""
    saved = F["BASE"]["load_file"](HERE.parent/"books.json.gz")
    for key,doors in saved["roster"].items():
        u=int(key)
        assert u not in roster or roster[u]==doors
        roster[u]=doors
    home_list = (7,18,35,52)
    signatures, books = {}, {}
    for k in (6,12,24):
        for buyer in (5,12,25):
            case = (buyer,k)
            tape = saved["books"]["97"]["bids"][str(k)][str(buyer)]
            sent,_ = F["BASE"]["tickets"](tape,roster,data["sink"])
            counts = Counter()
            for (u,v),amount in sent.items():
                if v!=data["sink"]:
                    counts[v] += amount
            for u,v in zip(home_list,(0,7,18,35)):
                signed = bytes.fromhex(tape[str(u)])
                assert signed[0]>=3 and roster[u][1][signed[0]-3]==v
                assert len(signed)==2*counts[u]
            signatures[case]=counts
            books[case]=tape

    # Group by exact local words, including the order of receipts and issues.
    word_bins=defaultdict(set)
    for case,tape in books.items():
        word_bins[tuple(tape[str(u)] for u in home_list)].add(case)
    repeated={frozenset(cases) for cases in word_bins.values() if len(cases)>1}
    assert len(word_bins)==7 and repeated=={frozenset(((12,6),(25,6))),
                                            frozenset(((5,6),(25,12)))}

    def classes(homes):
        bins=defaultdict(set)
        for case,counts in signatures.items():
            bins[tuple(counts[u] for u in homes)].add(case)
        return list(bins.values())

    def identifies_payer(homes):
        return all(len({buyer for buyer,k in cases})==1 for cases in classes(homes))

    assert {frozenset(cases) for cases in classes(home_list)} == {frozenset(cs) for cs in word_bins.values()}
    def local_words(case,station):
        return bytes.fromhex(books[case].get(str(station),""))
    observed={int(u) for tape in books.values() for u in tape} - {5,12,25}
    assert len(observed)==172
    singles={u for u in observed if identifies_payer([u])}
    assert singles=={3,10,29,44,65}
    assert all(len(classes([u]))==9 for u in singles)
    assert not identifies_payer([7]) and not identifies_payer([14]) and len(classes([7,14]))==9
    assert sum(identifies_payer(pair) for pair in combinations(sorted(observed),2))==2073
    expected={
        (5,6):(8,5,4,4,5,12), (12,6):(6,3,1,2,8,9), (25,6):(6,3,1,2,9,6),
        (5,12):(15,9,6,8,14,21), (12,12):(9,5,4,4,13,16), (25,12):(8,5,4,4,11,9),
        (5,24):(23,14,11,12,22,37), (12,24):(20,13,10,11,21,29), (25,24):(16,9,6,8,24,22),
    }
    for case,expect in expected.items():
        assert tuple(signatures[case][u] for u in (*home_list,3,14))==expect
        for u in singles | {7,14,18,35,52}:
            assert len(local_words(case,u))==2*signatures[case][u]
        print("payer/bid",case,"receipts at 7,18,35,52,3,14",expect)
    print("Independent single-receiver count assays",sorted(singles),"among",len(observed),"working nonbuyers.")

def main():
    if not __debug__:
        raise SystemExit("Enable assertions.")
    data,roster,stock,hand,old,_ = RESPONSE["inputs"]()
    load = F["BASE"]["load_file"]
    free = F["P"]["FREE_READ"]["recorded_route"]
    budgets = (95,97,98,100)
    assert set(stock.values()) <= {0,1}
    for q in budgets:
        pages = data["panels"][str(q)]["source"]
        issues,_ = F["BASE"]["tickets"](pages,roster,data["sink"])
        # The source shot has just one grant origin. Check bilateral payments and
        # replay the holding/ready-door conservation for that declared purchase.
        s,h = stock.copy(),hand.copy()
        F["update"](s,h,pages,{5:q})
        assert stock[5]==s[5]==1
        assert sum(n for (u,v),n in issues.items() if u==5)-sum(n for (u,v),n in issues.items() if v==5)==q
        for home,first in FIRST.items():
            tape = bytes.fromhex(pages[str(home)])
            assert tape[0]>=3 and roster[home][1][tape[0]-3]==first
            arrivals = Counter(roster[home][1][op-3] for op in tape if op>=3)
            assert arrivals=={u:n for (u,v),n in issues.items() if v==home}
            if q in (97,98):
                assert arrivals==Q97[home]
        print("source",q,"first payer on each local clock",FIRST)
    held = load(HERE.parents[1]/"books.json.gz")
    considered = [("97, donor 12",12,held["97"]["12-14"]["12"]),
                  ("98, donor 0",0,old["books"]["98"]["flights"]["0"])]
    for title,donor,pages in considered:
        walk,_ = free(donor,pages,roster,data["sink"])
        visits = {}
        for before,home,after in ((33,52,33),(16,7,16),(7,18,35),(18,35,52)):
            visits[home] = visit(walk,pages,roster,home,before,after)
            assert (FIRST[home]==before)==(home!=7)
            assert (FIRST[home]==after)==(home==52)
        print(title,"local receipt numbers within the flight at these passages",visits)
    blank = held["95"]["12-14"]["12"]
    walk,_ = free(12,blank,roster,data["sink"])
    assert all(home not in walk for home in FIRST)
    print("The 95-source donor-12 control visits none of the four named stations.")
    active_bids(data,roster)


if __name__=="__main__":
    main()
