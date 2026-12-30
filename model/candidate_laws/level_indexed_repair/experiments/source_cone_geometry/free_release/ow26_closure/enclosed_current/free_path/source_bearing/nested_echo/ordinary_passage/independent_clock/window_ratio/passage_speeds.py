"""Sharp common-clock constraints on three work rulers along a recorded free passage."""

from fractions import Fraction
import gzip
import json
from math import isqrt
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
PRICES = HERE.parents[1] / "clock_sweep/higher_dose/signed_clock/source_transfer/source_reading/adjacent_response/same_flight_prices"
PRICE = run_path(str(PRICES / "forecast.py"))
HOMES = (7,18,35,52)


def books(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def ratio_bracket(a,b,c):
    # Enclose (sqrt(c)-sqrt(b))/(sqrt(b)-sqrt(a)); the range denominator cancels.
    assert a < b <= c
    if b == c:
        return Fraction(0), Fraction(0)
    scale = 10**9
    sa,sb,sc = (isqrt(x*scale*scale) for x in (a,b,c))
    return Fraction(sc-sb-1,sb-sa+1), Fraction(sc-sb+1,sb-sa-1)


def main():
    if not __debug__:
        raise SystemExit("Enable assertions.")
    data, roster, _, _, old, _ = PRICE["P"]["inputs"]()
    charges = books(PRICES / "books.json.gz")
    for key,ports in charges["roster"].items():
        u=int(key)
        assert u not in roster or roster[u]==ports
        roster[u] = ports
    archived = books(PRICES.parent / "books.json.gz")
    route = PRICE["F"]["P"]["FREE_READ"]["recorded_route"]
    paths = []
    for source, buyer, book in ((97,12,archived["97"]["12-14"]["12"]),
                                (98,0,old["books"]["98"]["flights"]["0"])):
        walk,_ = route(buyer,book,roster,data["sink"])
        assert tuple(walk[31:35]) == HOMES and len(walk)==41
        for u in (18,35):
            # Each has just one receipt on that flight, followed by its relay issue.
            tape = bytes.fromhex(book[str(u)])
            assert walk.count(u)==1 and len(tape)==2 and tape[0]>=3 and tape[1]<3
        print("Source",source,"buyer",buyer,"flight receipts 31–34:",walk[31:35])
        paths.append(walk)
    assert paths[0][1:] == paths[1][1:]
    target = {}
    tickets = PRICE["F"]["BASE"]["tickets"]
    for bid, readouts in charges["books"]["97"]["bids"].items():
        issues = {int(u):tickets(tape,roster,data["sink"])[1] for u,tape in readouts.items()}
        squared = [issues[u][u]+issues[5][5]-issues[u][5]-issues[5][u] for u in HOMES]
        a,b,c,d = squared
        target[int(bid)] = (ratio_bracket(a,b,c),ratio_bracket(b,c,d))
    for i,order in enumerate(((6,24,12),(24,12,6))):
        bounds = [target[bid][i] for bid in order]
        assert all(hi < lo for (_,hi),(lo,_) in zip(bounds,bounds[1:]))
        assert all(hi < Fraction(1,2) for _,hi in bounds)
        assert (bounds[0] == (0,0)) == (i==1)
        print("Ascending thresholds",[(bid,round(float(target[bid][i][0]),6)) for bid in order])
    # Positive duration ratios can vary independently. The two internal reception
    # positions subdivide the fixed span T as 1 : d2/d1 : (d2/d1)*(d3/d2).
    cuts1 = [Fraction(0)] + [target[b][0][1] for b in (6,24,12)]
    cuts2 = [Fraction(0)] + [target[b][1][1] for b in (12,6)]
    def sample(cuts):
        return [(a+b)/2 for a,b in zip(cuts,cuts[1:])]+[cuts[-1]+1]
    seen = set()
    for r in sample(cuts1):
        for t in sample(cuts2):
            spans = (1,r,r*t)
            T = sum(spans)
            left,mid = spans[0]/T, (spans[0]+spans[1])/T
            assert 0 < left < mid < 1
            outcome = []
            for i,val in enumerate((r,t)):
                signs = []
                for bid in (6,12,24):
                    low,high = target[bid][i]
                    assert val < low or val > high
                    signs.append(bid if val>high else 0)
                outcome.append(tuple(x for x in signs if x))
            seen.add(tuple(outcome))
    assert len(seen)==12
    print("Exactly 12 strict pairs of three-meter speed patterns are attainable.")


if __name__=="__main__":
    main()
