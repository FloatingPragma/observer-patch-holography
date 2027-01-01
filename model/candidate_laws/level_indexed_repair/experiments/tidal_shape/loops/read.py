"""Audit the two unrestricted paths against local words, then read just 18."""
from collections import Counter, defaultdict
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
DESIGN = run_path(str(HERE/"setup_routes.py"))


def sparse(doors, incoming, hands):
    """An independent prefix on physical names. Untouched homes have no surplus."""
    extra = Counter({18:2})
    books = defaultdict(bytearray)
    issued = Counter()
    ready = hands.copy()
    for lane in range(20):
        arrivals = defaultdict(list)
        assert extra.total() == 2 and all(x >= 0 for x in extra.values())
        for u in sorted(extra):
            if u%2 != lane%2:
                continue
            for _ in range(extra[u]):
                k = ready[u]
                v = doors[u][k]
                assert u%2 != v%2
                books[u].append(k)
                issued[u,v] += 1
                ready[u] = (k+1)%3
                extra[u] -= 1
                arrivals[v].append(3+incoming[v].index(u))
        for u,slots in arrivals.items():
            books[u].extend(sorted(slots))
            extra[u] += len(slots)
        if sum(x<3 for x in books[18])>=3:
            return {str(u):w.hex() for u,w in books.items()},issued
    raise AssertionError("No detector reading")


def observe(word, incoming):
    # Read only the payer(s) that 18 received before its third issue.
    assert max(word[:2])<3 and word[2]>=3
    stop = next(i for i in range(2,len(word)) if word[i]<3)
    return [incoming[k-3] for k in word[2:stop]]


def archive():
    # Independent, unprogrammed q97 records.
    turns = run_path(str(HERE.parents[1]/"source_cone_geometry/free_release/ow26_closure/enclosed_current/free_path/source_bearing/nested_echo/ordinary_passage/clock_sweep/higher_dose/signed_clock/source_transfer/source_reading/adjacent_response/same_flight_prices/work_chart/source_meter/source_profile/exterior_flights/bearings/two_stars/repeated/intervals/turns/routes.py"))
    rows = turns["RAW"]["pairs"]
    loop = (18,*DESIGN["CASES"][1][0],18)
    for name,row in rows.items():
        shots = row["train"]["shots"]
        count=Counter()
        assert len(shots)==128
        for j,shot in enumerate(shots,1):
            path,_=turns["R"]["route"](shot["grant"][0], shot["books"], turns["ROSTER"], turns["SINK"])
            for i in range(len(path)-6):
                piece=tuple(path[i:i+7])
                if piece in (loop,loop[::-1]):
                    count[1 if piece==loop else -1]+=1
            if j==25:
                assert tuple(path[39:46]) == loop
                assert int(shots[j-2]["credit18"])+path[1:40].count(18) == 84
        assert count[1] and not count[-1]
        print(name,"exact laps from 18",count[1],count[-1])


def check():
    data=json.loads(gzip.decompress((HERE/"books.json.gz").read_bytes()))
    pos={int(k):tuple(v) for k,v in data["positions"].items()}
    doors={int(k):v for k,v in data["doors"].items()}
    assert len(pos)==len(set(pos.values()))==41 and len(doors)==24
    assert all(0<=h<20*4**202 and h%257!=139 and u%2==lane for u,(h,lane) in pos.items())
    assert len(data["cases"])==18
    scores=Counter()
    for name,signal,ref in DESIGN["schedule"]():
        hands=DESIGN["enrol"](doors,signal,ref)
        readings=[]
        for flip,words in zip((False,True),data["cases"][name],strict=True):
            priority={u:sorted(ns,key=pos.get,reverse=(u==18 and flip)) for u,ns in doors.items()}
            computed,paid=sparse(doors,priority,hands)
            assert computed==words
            received=Counter((priority[int(v)][c-3],int(v)) for v,w in words.items()
                             for c in bytes.fromhex(w) if c>=3)
            assert received==paid
            # Both paths up to the first return. A short arm is never
            # extrapolated past the recorded release.
            n=min(len(signal),len(ref))-1
            expected=Counter((u,v) for path in (signal,ref) for u,v in zip(path[:n],path[1:n+1]))
            assert not expected-paid
            seen=observe(bytes.fromhex(words["18"]),priority[18])
            assert sorted(seen)==sorted(p[-2] for p in (signal,ref) if len(p)==n+1)
            scores[len(ref)-len(signal),len(seen)]+=1
            readings.append(seen)
        assert readings[0]==readings[1][::-1]
    assert scores=={(-2,1):12,(0,2):12,(2,1):12}
    print(scores)
    archive()


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
