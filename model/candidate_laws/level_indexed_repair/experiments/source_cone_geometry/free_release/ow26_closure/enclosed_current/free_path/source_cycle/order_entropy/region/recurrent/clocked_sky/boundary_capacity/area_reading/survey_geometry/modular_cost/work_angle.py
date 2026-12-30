"""Test an independent work-triangle angle against the clock-priced regional observable."""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from itertools import combinations
from math import log
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
M = run_path(str(HERE / "read.py"))
QUERY, G = M["QUERY"], M["G"]
REC = M["B"]["REC"]
AREA = run_path(str(REC / "work_area/read.py"))
PAIRS = tuple(combinations(range(4), 2))


def ruler(panel, state, shots, n):
    sites = panel["sites"]
    zero = dict.fromkeys(sites, 0)
    opening = AREA["PAYMENTS"]["State"](dict(zip(sites, state, strict=True)),
                                        dict.fromkeys(sites, 1), zero, zero)
    paid = []
    for u, shot in zip(sites, shots, strict=True):
        assert (shot["payer"], shot["units"]) == (u, n)
        cost, end = AREA["reconcile"](panel, opening, shot)
        assert n != 18 or end == state
        paid.append(cost)
    return {(i,j): Q(paid[i][i]+paid[j][j]-paid[i][j]-paid[j][i],3*n) for i,j in PAIRS}


def angle(lengths):
    a,b,c = (lengths[k] for k in ((0,1),(0,2),(1,2)))
    assert a+c>b and (a+c-b)**2 < 4*a*c
    return (a+c-b)**2/(4*a*c)  # cos² at 7, between 0 and 33


def main():
    panel, moves, routes, states, last = QUERY["PLAN"]["census"]()
    priced = AREA["load"](REC/"work_area/books.json.gz")["2026/1"]
    rulers = {(s,n):ruler(panel,s,priced["".join(map(str,s))][str(n)],n)
              for s in states for n in (17,18)}
    events = {d:[moves[s][u] for s in states for u in panel["sites"] if routes[s,u][0][-1]==(33,d)]
              for d in (0,1)}
    reference = Counter(last[s][:2] for s in events[0])
    assert reference.total()==36 and reference == Counter(last[s][:2] for s in events[1])
    groups = defaultdict(set)
    for s in events[0]+events[1]:
        groups[angle(rulers[s,17])].add(reference[last[s][:2]])
    assert len(groups)==12 and all(len(v)==1 for v in groups.values())
    lookup = {k:next(iter(v)) for k,v in groups.items()}
    assert set(lookup.values()) == {2,3,7,10}
    gap = min(abs(x-y) for x in lookup for y in lookup if lookup[x]!=lookup[y])
    assert gap == Q(1,3828) and len({angle(rulers[s,18]) for s in events[0]+events[1]}) == 1
    for keys in combinations(PAIRS,2):
        labels = defaultdict(set)
        for s in events[0]+events[1]:
            labels[tuple(rulers[s,17][e] for e in keys)].add(reference[last[s][:2]])
        assert any(len(v)>1 for v in labels.values())

    # In the previously registered fixed-frequency 65→7 weight transfer the
    # measured volume distributions of the 17-unit ruler differ at both doors.
    # Two equal conditional-volume counts cancel; retain signed differences.
    for door, expected in ((0,(Q(59267,19101744),Q(121,39304))),
                           (1,(Q(60865,19101744),Q(58451,19101744)))):
        by_donor = {}
        for payer in (7,65):
            cohorts = [moves[s][payer] for s in states if routes[s,payer][0][-1]==(33,door)]
            assert len(cohorts)==3
            by_donor[payer] = Counter(AREA["tetrahedron"](rulers[t,17],(0,1))[1] for t in cohorts)
        add,drop = expected
        difference = by_donor[7].copy()
        difference.subtract(by_donor[65])
        assert +difference=={add:2} and -difference=={drop:2} and add>drop

    # 0's actually funded restoring queries identify which independently priced
    # setting to join. Source labels and inside science words are withheld here.
    mark_count = Counter()
    warm = len(QUERY["PLAN"]["F"]["F"]["LAB"]["WARM"])
    root = HERE.parents[2]
    active = QUERY["read_book"](root/"area_reading/common_receipts/books.json.gz")["drives"]
    for name, bank in active.items():
        science = list(G["routes"](panel,QUERY["read_book"](root/"area_reading"/f"{name}-books.json.gz")))[warm:]
        words = list(QUERY["slices"](bank))[warm:]
        assert len(words)==7*len(science)
        for j, (_, terminal, inside) in enumerate(science):
            if terminal[0]!=33:
                continue
            inquiry = words[7*j+1:7*j+7]
            recovered = QUERY["previous_doors"](b"".join(w[0] for w in inquiry),panel)
            state = tuple((v+1)%3 for v in recovered)
            assert lookup[angle(rulers[state,17])]==reference[inside[:2]]
            mark_count[name,terminal[1]]+=1
    assert mark_count == {("plus",0):288,("plus",1):288,("minus",0):360,("minus",1):360}

    # Two original contiguous pairs in one balanced bank. The first purchases
    # have congruent tetrahedra after only the outside leaves exchange labels.
    full = QUERY["read_book"](root.parent/"continuous/books.json.gz")
    recorded = list(G["routes"](panel,full))
    words = list(QUERY["slices"](full))
    assert full["collector"]==len(recorded)
    def segment(first):
        start = first-1
        rows = recorded[start:start+2]
        assert recorded[start-1][2] == (2,0,2,1) and rows[-1][2]==(0,0,1,1)
        assert [end for _,end,_ in rows]==[(33,0),(33,1)]
        return ([r[0][0] for r in rows], [tuple((v+1)%3 for v in row[2]) for row in rows],
                [Counter(a+b) for a,b in zip(words[start],words[start+1],strict=True)])
    order, left, tickets = segment(145)
    reverse, right, other = segment(447)
    assert (order,reverse)==([0,33],[33,0]) and tickets==other and left[1]==right[1]
    swap = (0,1,3,2)
    for n in (17,18):
        a,b = rulers[left[0],n],rulers[right[0],n]
        assert all(a[i,j]==b[tuple(sorted((swap[i],swap[j])))] for i,j in PAIRS)
        assert AREA["tetrahedron"](a,(0,1)) == AREA["tetrahedron"](b,(0,1))
    a,b = (angle(rulers[s,17]) for s in (left[0],right[0]))
    assert (a,b) == (Q(64,231),Q(17,56)) and (lookup[a],lookup[b])==(7,2)
    balanced = Counter(last[s][:2] for s in events[0])
    measured = Counter(x[:2] for _,end,x in recorded[warm:warm+864] if end==(33,0))
    assert measured==Counter({x:4*n for x,n in balanced.items()})
    assert (last[left[0]][:2],last[right[0]][:2])==((0,0),(2,0))
    delta_k=log(Q(7,2))/144
    kl=(27*log(Q(27,28))+9*log(Q(9,8)))/144
    print("Matched",sum(mark_count.values()),"marks in two instrumented drives; least inter-price angle gap",gap)
    print("145–146 vs 447–448: congruent work tetrahedra; angle squares",a,b,"and prices ln(36/7), ln(36/2).")
    print("One legal substitution per balanced 144 marks: modular change",delta_k,"KL",kl,"entropy change",delta_k-kl)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
