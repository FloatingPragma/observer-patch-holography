"""Retrospective information in the remote journals, and minimal panels on the recorded menu."""
from collections import defaultdict
from itertools import combinations
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE / "read.py"))
SIX = (3, 7, 18, 35, 52, 1)


def groups(signatures):
    bins = defaultdict(list)
    for i, value in enumerate(signatures):
        bins[value].append(i)
    return list(bins.values())


def unresolved(signatures):
    """Bit k represents a pair of trials that this receiver cannot distinguish."""
    return sum((x == y) << k for k,(x,y) in enumerate(combinations(signatures,2)))


def smallest_panel(masks, ntrials, limit):
    # Silent homes have all bits set. Equivalent partitions can supply one representative.
    by_mask = {}
    for home,mask in sorted(masks.items()):
        by_mask.setdefault(mask,home)
    all_pairs = (1 << (ntrials*(ntrials-1)//2)) - 1
    candidates = sorted((home,mask) for mask,home in by_mask.items() if mask != all_pairs)

    def search(first, remaining, depth):
        if remaining == 0:
            return ()
        if depth == 0:
            return None
        for i in range(first,len(candidates)):
            home,mask = candidates[i]
            after = remaining & mask
            if after != remaining:
                tail = search(i+1,after,depth-1)
                if tail is not None:
                    return (home,*tail)
        return None

    for size in range(1,limit+1):
        found = search(0,all_pairs,size)
        if found is not None:
            return found
    raise AssertionError("No separating panel in the search range")


def main():
    book = R["read"](HERE/"books.json.gz")
    training = R["read"](HERE.parents[1]/"books.json.gz")
    data,roster,*_ = R["P"]["P"]["inputs"]()
    for key,row in training["roster"].items():
        assert int(key) not in roster or roster[int(key)]==row
        roster[int(key)] = row
    trials = sorted(book["source_books"])
    fund = [tuple(book["funding"][t]) for t in trials]
    assert len(trials)==len(set(fund))==58
    words = [{int(k):bytes.fromhex(v) for k,v in book["source_books"][t].items()} for t in trials]
    routes = [R["P"]["F"]["P"]["FREE_READ"]["recorded_route"](
        12,book["probe_books"][t],roster,data["sink"])[0] for t in trials]
    # First compare entire source-window journals without their donor labels or later probes.
    six_words = [tuple(w.get(u,b"") for u in SIX) for w in words]
    for frame in (5,6):
        bins = groups([r[:frame] for r in six_words])
        assert len(bins)==54 and sum(len(g)==1 for g in bins)==52
        collisions = {frozenset(fund[i] for i in g) for g in bins if len(g)>1}
        assert collisions == {frozenset((12,n) for n in (7,8,9)),
                              frozenset((25,n) for n in (6,7,8))}
    projected = [tuple(sum(op>=3 for op in local) for local in row[:5]) for row in six_words]
    clock_groups = groups(projected)
    assert len(clock_groups)==40 and sum(len(g)*(len(g)-1)//2 for g in clock_groups)==21
    for only_new,expected in ((False,(58,25,25,33)),(True,(48,20,20,27))):
        totals = [0]*4
        for g in clock_groups:
            n = sum(not only_new or fund[i][1] not in (0,6,12,24) for i in g)
            for j,values in enumerate(([fund[i][0] for i in g],[fund[i][1] for i in g],
                                      [tuple(routes[i]) for i in g],[routes[i][1] for i in g])):
                totals[j] += n*(len(set(values))==1)
        assert tuple(totals)==expected

    # Read the seventh incoming event locally. Merge slot 1 and silence by window end.
    seventh = [tuple(k-3 for k in w.get(42,b"") if k>=3)[6:7] for w in words]
    tag = [s[0] if s else 1 for s in seventh]
    assert len(set(zip(six_words,tag)))==58
    for donor,start,ports,exits,ends in ((12,7,((),(2,),(0,)),(25,5,25),(311,274,49)),
                                         (25,6,((2,),(0,),(1,)),(27,5,5),(207,311,250))):
        ids = [fund.index((donor,n)) for n in range(start,start+3)]
        assert tuple(seventh[i] for i in ids)==ports
        assert tuple(routes[i][1] for i in ids)==exits and tuple(routes[i][-1] for i in ids)==ends
    i = fund.index((5,10))
    assert projected[i] == (10,9,5,5,6) and projected.count(projected[i])==1
    assert routes[i][:4]==[12,25,10,3] and (len(routes[i])-1,routes[i][-1])==(45,207)

    homes = sorted(set().union(*(w.keys() for w in words))-{5,12,25})
    assert len(homes)==172
    full, ports = {},{}
    for home in homes:
        tapes = [w.get(home,b"") for w in words]
        full[home] = unresolved(tapes)
        ports[home] = unresolved([tuple(t.count(k) for k in (3,4,5)) for t in tapes])
    assert smallest_panel(full,58,2)==(14,27)
    assert smallest_panel(ports,58,4)==(3,14,27,42)
    print("Five credit totals identify the payer in 48/48 held purchases against the full menu.")
    print("Two identical-journal triples. A ternary read at 42 separates every case retrospectively.")
    print("Minimum complete-journal panel: 2. Minimum incoming-port count panel: 4.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
