"""Replay the matched collar, the sparse order reversal and the circulation test."""
from collections import Counter, defaultdict
import gzip
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
TURNS = HERE.parents[1]/"source_cone_geometry/free_release/ow26_closure/enclosed_current/free_path/source_bearing/nested_echo/ordinary_passage/clock_sweep/higher_dose/signed_clock/source_transfer/source_reading/adjacent_response/same_flight_prices/work_chart/source_meter/source_profile/exterior_flights/bearings/two_stars/repeated/intervals/turns"

RING = (5,12,27,46,31,14)
A,B,C = ("3,3,0,0,0","4,1,1,0,0","4,0,1,0,1")


def continue_opening(roster, sink, opening, grants):
    # The settled opening continues with the odd lane first, as witnessed
    # by the first paying lane on the fully occupied purchase.
    stocks = {int(u):v[0]+grants.get(int(u),0) for u,v in opening.items()}
    initial = sum(stocks.values())
    occupied = {u for u,n in stocks.items() if n > 0}
    hand = {int(u):v[1] for u,v in opening.items()}
    out = defaultdict(bytearray)
    loss, idle, lane = 0,0,1
    while idle<2:
        arrivals = defaultdict(list)
        idle += 1
        for u in stocks:
            if u%2 != lane:
                continue
            for _ in range(min(3,stocks[u]-1)):
                idle = 0
                v = roster[u][0][hand[u]]
                out[u].append(hand[u])
                hand[u]=(hand[u]+1)%3
                stocks[u] -= 1
                if v==sink:
                    loss += 1
                else:
                    assert v%2 != lane
                    arrivals[v].append(3+roster[v][1].index(u))
        for u,slots in arrivals.items():
            out[u].extend(sorted(slots))
            stocks[u] += len(slots)
        lane = 1-lane
    assert loss + sum(stocks.values()) == initial
    # A calibration can cover more stations than the later purchase reaches.
    assert all(n == int(u in out or u in occupied) for u,n in stocks.items())
    return out, loss, stocks


def settle(roster, sink, trial, grants):
    out, loss, stocks = continue_opening(roster, sink, trial["opening"], grants)
    assert loss == trial["loss"] and set(stocks.values()) == {1}
    assert {str(u):w.hex() for u,w in out.items()} == trial["words"]
    return out


def answer(u, word, roster):
    return tuple((x//3,roster[u][x//3][x%3]) for x in word)


def order(books, roster, second):
    record = {u: answer(u,books[u],roster) for u in (12,5,27,0)}
    p,q = (5,27) if second else (27,5)
    assert record[12][:4] == (((0,5),(0,25),(1,5),(0,27)) if second else
                               ((0,25),(0,27),(1,27),(0,5)))
    assert record[q][0] == (1,12)
    if second:
        assert record[5][:4] == ((1,12),(0,0),(1,0),(0,12))
        assert record[0][:2] == ((1,5),(0,5))
    else:
        assert record[27][:2] == ((1,12),(0,12))
    assert record[p][0] == (1,12)
    arrivals = {h:[j for j,t in enumerate((i for k,i in record[h] if k),1) if t==12]
                for h in (5,27)}
    assert arrivals == ({5:[1,3,6],27:[1,2]} if second else {5:[1,4],27:[1,2,5]})
    assert 18 not in books or not books[18]


def slots(books, roster):
    result = {}
    for i,u in enumerate(RING):
        w = answer(u,books[u][:12],roster)
        assert len(w)==12 and w[:6]==w[6:]
        first = w[:6] if u%2 else w[3:6]+w[:3]
        assert [k for k,t in first] == [0,0,0,1,1,1]
        for v in (RING[i-1],RING[(i+1)%6]):
            result[u,v] = (first.index((0,v)),first.index((1,v)))
    return result


def circulation(ports,roster,factor):
    # A family of local phase calibrations. Dates reconstruct only the
    # two fully occupied turns, and use freely chosen clock origins.
    def delivery(u,v):
        issue = ports[u,v][0]
        receiving = ports[v,u][1]-3
        assert roster[v][1][receiving]==u and sorted(roster[v][1])==roster[v][1]
        return 1000+8*(u+v)-factor*ports[v,u][0]-issue
    for u in RING:
        # All three sender slots must occur in receiver order, even
        # for the third door not in the loop. Use the actual first side.
        v = RING[RING.index(u)-1]
        first = (roster[u][0].index(v)-ports[u,v][0])%3
        r = [1000+8*(u+j)-factor*((roster[u][0].index(j)-first)%3) for j in roster[u][1]]
        assert 2<r[0]<r[1]<r[2]<2000
    delta=0
    for i,u in enumerate(RING):
        v=RING[i-1]
        p,m=delivery(v,u),delivery(u,v)
        assert min(p,m)>0
        if factor==1:
            assert p==m
        delta += p-m
    return delta


def check():
    raw = json.loads(gzip.decompress((HERE/"source.json.gz").read_bytes()))
    old = json.loads(gzip.decompress((TURNS/"books.json.gz").read_bytes()))
    assert set(raw)=={A,B,C}
    panels, contrasts = {}, {}
    collar = [0,5,12,14,25,27,29,31,44,46,50,71]
    dates = {A:[152,152,104,86,100,150],B:[151,153,104,86,100,150],
             C:[151,152,103,86,100,150]}
    for key,row in raw.items():
        roster = {int(u):v for u,v in row["roster"].items()}
        assert [row["start"][str(h)][0] for h in RING] == dates[key]
        assert row["start"]["18"][0]==57
        assert set(collar) == set(RING).union(*(roster[h][0] for h in RING))
        for label, expected in (("collar",dict.fromkeys(collar,7)),
                                ("inside",dict.fromkeys(RING,7)), ("two",{12:2})):
            trial = row[label]
            assert {int(h):q for h,q in trial["grants"].items()} == expected
            exposed = dict(trial,opening={u:row["start"][u][2:] for u in trial["words"]})
            books = settle(roster,row["sink"],exposed,expected)
            if label == "two":
                order(books,roster,key==B)
                print(key,"credits after two units",[(u,sum(k>=3 for k in books[u])) for u in RING])
                continue
            matching = [u for u in RING if books[u][:12].hex()==old[key]["words"][str(u)]]
            if label=="inside":
                assert not matching
            else:
                assert matching==list(RING)
                panels[key]=slots(books,roster)
                contrasts[key]=[circulation(panels[key],roster,t) for t in (0,1,2)]
    assert panels[A]==panels[C] and contrasts[A]==contrasts[C]
    assert [a-b for a,b in zip(contrasts[A],contrasts[B])] == [3,0,-3]
    changed={k:(v,panels[B][k]) for k,v in panels[A].items() if v!=panels[B][k]}
    assert changed=={(12,5):((2,3),(0,3)),(12,27):((1,5),(2,5))}
    for label in ("collar","inside","two"):
        assert raw[A][label]==raw[C][label]
    # Sum each matched directed delivery minus the reverse. Each local
    # slot has its own symbol. Reader origins and all other slots cancel.
    def symbols(ports):
        terms = Counter()
        for i,u in enumerate(RING):
            for v,sgn in ((RING[i-1],1),(RING[(i+1)%6],-1)):
                for k in ports[u,v]:
                    terms[u,k] += sgn
        return terms
    diff = symbols(panels[A])
    diff.subtract(symbols(panels[B]))
    assert diff == Counter({(12,2):2,(12,1):-1,(12,0):-1})
    print("Signed excess A minus B is 2I3 − I2 − I1 at 12. Routed control is zero.")


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
