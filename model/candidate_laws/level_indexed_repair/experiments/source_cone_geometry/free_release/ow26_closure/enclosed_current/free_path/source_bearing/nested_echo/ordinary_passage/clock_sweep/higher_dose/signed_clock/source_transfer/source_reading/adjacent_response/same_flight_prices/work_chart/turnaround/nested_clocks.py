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


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    compare()
