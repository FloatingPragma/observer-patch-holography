"""Compare receipt intervals nested inside a single paid return to observer 5."""
import gzip
import json
from collections import defaultdict
from fractions import Fraction
from math import sqrt
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE / "read.py"))


def compare():
    books = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
    *_, roster, sink, _ = R["P"]["P"]["opening"]()
    route = R["F"]["P"]["FREE_READ"]["recorded_route"]
    question, _ = route(5, books["question"], roster, sink)
    arm = books["arms"]["35"]
    reply, _ = route(35, arm["separate_reply"], roster, sink)
    direct, _ = route(18, books["arms"]["18"]["separate_reply"], roster, sink)
    via = question[question.index(18):question.index(35)] + reply[:reply.index(5)+1]
    excess = via.index(18, 1)
    assert excess == 16 and via[excess:] == direct[:direct.index(5)+1]
    assert set(question[question.index(35)+1:]).isdisjoint(reply)
    chain = question[:question.index(35)] + reply[:reply.index(5)+1]

    # Follow the matching tickets before the branching question and reply.
    # A local elapsed interval uses successive signed receipts, including all
    # intervening receipts in that home’s complete journal.
    receipts = defaultdict(list)
    for index, (payer, home) in enumerate(zip(chain, chain[1:]), 1):
        receipts[home].append((index, payer))
    before = books["opening_marks"]
    watches = (5, 18, 35, 56, 37, 58, 87)
    indices = {}
    for u in watches:
        starting_credit = before.get(str(u), [0, 0])[1]
        takes = [(other, credit) for kind, other, credit
                 in R["named"](arm["prompt"], u, roster, starting_credit)
                 if kind == "take"]
        prefix = receipts[u]
        assert takes[:len(prefix)] == [(payer, starting_credit + i)
                                       for i, (_, payer) in enumerate(prefix, 1)]
        indices[u] = [position for position, _ in prefix]
    assert [(u, len(indices[u])) for u in watches] == list(zip(watches, (2,3,2,3,3,2,2)))
    outer = {u: (indices[u][0], indices[u][-1]) for u in watches}

    def contains(interval, enclosed):
        return interval[0] < enclosed[0] < enclosed[1] < interval[1]

    assert contains(outer[5], outer[18])
    assert contains(tuple(indices[18][:2]), outer[35])
    assert contains(outer[35], outer[56])
    assert contains(tuple(indices[56][1:]), outer[37])
    assert contains(tuple(indices[37][:2]), outer[58])
    assert contains(outer[58], outer[87])
    assert before["5"][1] == 142 and before["18"][1] == 52 and before["35"][1] == 35

    # The two extra gaps between the 18 and 35 receipts contain a measured
    # 18→35 and 35→18 transfer. For the outer intervals, bound their gaps by
    # each successive pair of surveyed homes on the tagged path.
    d = (5,7,12,16,18,25,33,35,52)
    a,b = outer[5]
    h,j = outer[18]
    a1,b1 = indices[18][:2]
    h1,j1 = outer[35]
    anchor = lambda lo,hi: [u for u in chain[lo:hi+1] if u in d]
    assert anchor(a,h) == [5,7,18] and anchor(j,b) == [18,7,25,12,5]
    assert anchor(a1,h1) == [18,35] and anchor(j1,b1) == [35,18]
    measurements = run_path(str(HERE.parent / "glued.py"))["measurements"]
    for bid, dist in measurements():
        assert dist[18,35] == Fraction(2,3)
        spans = (anchor(a,h), anchor(j,b))
        gap = sum(sqrt(dist[tuple(sorted((u,v)))])
                  for span in spans for u,v in zip(span, span[1:]))
        print(f"Bid {bid}: c × (5's one interval − 18's two intervals) ≥ {gap:.6f} (rounded).")
    print("5: 143→144 contains 18: 53→55. 18: 53→54 contains 35: 36→37.")
    print("Individually regular, same-coordinate receipt periods require T5 > 8 T87.")


def reversed_intervals(walk):
    """A consecutive receipt pair at each observer can enclose the other's pair."""
    positions = defaultdict(list)
    for step, home in enumerate(walk[1:], 1):
        positions[home].append(step)
    inside = set()
    for a, visits in positions.items():
        for left, right in zip(visits, visits[1:]):
            seen = set()
            for b in walk[left+1:right]:
                if b in seen:
                    inside.add((a, b))
                seen.add(b)
    return {a for a in inside if (a[1], a[0]) in inside}


def indexed_intervals(walk):
    """Each pair is identified by the observer and its two local receipt ordinals."""
    arrivals = defaultdict(list)
    for step, home in enumerate(walk[1:], 1):
        if home not in (7,52):
            arrivals[home].append(step)
    return {(home, ordinal): pair for home, steps in arrivals.items()
            for ordinal, pair in enumerate(zip(steps, steps[1:]))}


def journal_prefix(books, home, ordinal):
    tape = bytes.fromhex(books[str(home)])
    receipts = [i for i, word in enumerate(tape) if word >= 3]
    return tape[:receipts[ordinal]+1]


def check_two_launches(walks, probes):
    first, second = (indexed_intervals(walks[buyer]) for buyer in ("7","52"))
    shared = first.keys() & second.keys()
    early_cues = []
    for a in shared:
        for b in shared:
            x,y = first[a]
            p,q = first[b]
            j,k = second[a]
            m,n = second[b]
            if x < p < q < y and m < j < k < n:
                for end in (0,1):
                    cues = sum(journal_prefix(probes["7"],u,i+end) != journal_prefix(probes["52"],u,i+end)
                               for u,i in (a,b))
                    if end:
                        assert cues == 2
                    else:
                        early_cues.append(cues)
    return early_cues


def relative_rate_bounds(advance5, advance7):
    """Open interval of affine scale ratios allowed by the eight signed receipts."""
    x, y, z = map(Fraction, advance5)
    u, v, w = map(Fraction, advance7)
    if min(x, y, z, u, v, w) <= 0:
        raise ValueError("Each local phase advance must be positive.")
    return (y+z)/w, x/(u+v)


def compare_flights():
    folder = HERE.parent / "source_meter" / "source_profile" / "exterior_flights"
    flight = run_path(str(folder / "read.py"))
    opened = flight["load"](folder.parent / "books.json.gz")
    archive = flight["load"](folder / "books.json.gz")
    _, _, roster, sink, _ = flight["P"]["PRIOR"]["input_opening"]()
    for registration in (opened["enrolled"], archive["roster"]):
        for home, doors in registration.items():
            u = int(home)
            assert u not in roster or roster[u] == doors
            roster[u] = doors
    route = flight["BASE"]["P"]["FREE_READ"]["recorded_route"]
    key, = [key for key, case in opened["cases"].items()
            if case["funding"] == {"12": 1, "25": 4}]
    tape = archive["flights"][key]["7"]
    path, _ = route(7, tape, roster, sink)
    arrivals = {u: [i for i, other in enumerate(path[1:21], 1) if other == u]
                for u in (5, 7)}
    assert arrivals == {5: [2,14,16,18], 7: [4,6,10,20]}
    # Confirm the payers and exact receipt ordinals directly at both stations.
    for u, visits in arrivals.items():
        takes = [(other, tick) for kind, other, tick in R["named"](tape, u, roster, 0)
                 if kind == "take"]
        assert takes[:len(visits)] == [(path[step-1], i) for i, step in enumerate(visits, 1)]
    first, second, third, fourth = arrivals[5]
    early, middle, late, end = arrivals[7]
    assert first < early < middle < late < second < third < fourth < end
    assert relative_rate_bounds((1,1,1), (1,1,1)) == (2, Fraction(1,2))
    # Locations in the observed sequence give a feasible order control.
    # They are used only to test the criterion, never to price observer time.
    lengths = lambda visits: [b-a for a,b in zip(visits,visits[1:])]
    lower, upper = relative_rate_bounds(lengths(arrivals[5]), lengths(arrivals[7]))
    assert lower < 1 < upper
    # One 5 interval contains two 7 intervals, then one 7 interval contains
    # two at 5. This excludes even distinct positive constant periods here.
    # Same opening, different paid launcher. At each home the complete
    # incoming/outgoing/incoming word is identical between the nested trials.
    other, _ = route(52, archive["flights"][key]["52"], roster, sink)
    for walk, spans in ((path, ((7,20,62),(35,56,58))),
                        (other, ((35,15,27),(7,23,25)))):
        (_, start, end), (_, inner, final) = spans
        assert start < inner < final < end
        for u, i, j in spans:
            assert walk[i] == walk[j] == u and u not in walk[i+1:j]
            word = (walk[i-1], walk[i+1], walk[j-1])
            assert word == {7:(0,16,16),35:(56,18,18)}[u]
    count = priced = flights = matched_preparations = 0
    early_cues = []
    homes = {5,7,12,16,18,25,33,35,52}
    for receipt_key, probes in archive["flights"].items():
        walks = {}
        for buyer, books in probes.items():
            walk, _ = route(int(buyer), books, roster, sink)
            walks[buyer] = walk
            both = reversed_intervals(walk)
            count += bool(both)
            priced += any(a in homes and b in homes for a,b in both)
            flights += 1
        distinctions = check_two_launches(walks, probes)
        matched_preparations += bool(distinctions)
        early_cues.extend(distinctions)
        if receipt_key in opened["cases"] and opened["cases"][receipt_key]["funding"] == {"5":4,"12":5,"25":5}:
            intervals = {buyer:indexed_intervals(walk) for buyer,walk in walks.items()}
            assert [(intervals[u][18,0], intervals[u][0,0]) for u in ("7","52")] == [
                ((5,83),(7,9)), ((76,78),(14,90))]
    assert (matched_preparations,early_cues.count(1),early_cues.count(2),len(early_cues)) == (10,1,30,31)
    assert (count, priced, flights) == (162,55,436)
    print("One unsteered flight: one 5 interval encloses two at 7 and one 7 interval encloses two at 5.")
    print("162/436 free flights contain reciprocal enclosures; 55 have a pair of surveyed observers.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    compare()
    compare_flights()
