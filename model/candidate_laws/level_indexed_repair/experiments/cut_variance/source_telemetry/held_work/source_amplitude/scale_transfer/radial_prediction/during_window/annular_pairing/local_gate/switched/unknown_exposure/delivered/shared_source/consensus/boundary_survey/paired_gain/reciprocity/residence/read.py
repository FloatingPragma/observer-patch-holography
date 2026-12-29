"""Read the mean-transit observables from the bilateral journals of the 57-contact survey."""
from argparse import ArgumentParser
from collections import Counter, deque
from fractions import Fraction
from itertools import pairwise
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def read_window(row, sites, inside, gates, mode):
    words = {int(h): deque(bytes.fromhex(v)) for h, v in row["words"].items()}
    credits = {int(h): value for h, value in row["credits"].items()}
    serials = {int(h): counter.copy() for h, counter in row["starts"].items()}
    pages = {h: credit + sum(serials[h]) for h, credit in credits.items()}
    doors, endpoints = {}, {}
    histogram = Counter()
    entrance, stop = Counter(), Counter()
    dates = {"credit": Counter(), "entry": Counter()}
    for caller in sorted(gates, reverse=mode == "reverse"):
        for _ in range(3):
            h, inlet, visits = caller, None, 0
            while True:
                outgoing = words[h].popleft()
                side = outgoing & 7
                assert side < 3
                j = sites[h]["near"][side]
                serials[h][side] += 1
                pages[h] += 1
                if j not in sites:
                    assert h == caller and inlet is None
                    break
                incoming = words[j].popleft()
                assert (incoming & 7) == 3 + sites[j]["priority"].index(h)
                assert (incoming >> 3) == (outgoing >> 3)
                if j in credits:
                    credits[j] += 1
                    pages[j] += 1
                if h in inside or j in inside:
                    assert (h, j) not in doors
                    doors[h, j] = (credits[h], credits[j], h, side, serials[h][side],
                                   pages[h], pages[j])
                if h == caller and j in inside:
                    inlet = (h, j)
                    entrance[h] += 1
                    dates["credit"][h, credits[h]] -= 1
                    dates["entry"][h, pages[h]] -= 1
                if h in inside:
                    visits += 1
                if j not in inside or (mode == "shutter" and j == 62):
                    if inlet is not None:
                        assert inlet not in endpoints
                        endpoints[inlet] = j
                        stop[j] += 1
                        histogram[visits] += 1
                        dates["credit"][j, credits[j]] += 1
                        dates["entry"][j, pages[j]] += 1
                    break
                h = j
    assert not any(words.values())
    assert sum(histogram.values()) == len(endpoints) == 57
    offsets = {h: stop[h] - entrance[h] for h in stop.keys() | entrance.keys()
               if stop[h] != entrance[h]}
    if mode == "shutter":
        assert offsets[62] == 3
    else:
        assert not offsets and len(doors) == 492
        assert all((j, h) in doors for h, j in doors)
        assert Counter(h for h, j in doors if h in inside) == Counter({h: 3 for h in inside})
    return histogram, dates, doors, offsets


def first_moment(hist, order=1):
    return sum(n*(length if order == 1 else length*(length-1)) for length, n in hist.items())


def signed_dates(before, after):
    return [[h, x, after[h, x] - before[h, x]] for h, x in sorted(before.keys() | after.keys())
            if before[h, x] != after[h, x]]


def clock_coeffs(dates):
    coeffs = Counter()
    for (home, date), count in dates.items():
        coeffs[home] += date*count
    return coeffs


def edge_coeffs(doors):
    # At each end of a contact subtract its local issue date from its local
    # receipt date; the two directions can occur on different traversals.
    return {(h,j): (doors[j,h][1] - doors[h,j][0], doors[h,j][1] - doors[j,h][0])
            for h,j in doors if h < j}


def check_cycle(arms, path, programmes, expected):
    edges = []
    owed, earned, owed_pages, earned_pages = {}, {}, {}, {}
    for (lo, hi), key, lower in zip(pairwise(path), programmes, expected, strict=True):
        doors = arms[key][2]
        a, b = doors[lo, hi], doors[hi, lo]
        d_lo, d_hi = b[1] - a[0], a[1] - b[0]
        assert d_lo == -lower and d_hi == 1
        owed[lo] = (b[1],a[0])
        earned[hi] = (b[0],a[1])
        owed_pages[lo] = (b[6],a[5])
        earned_pages[hi] = (b[5],a[6])
        edges.append(dict(programme=key, stations=[lo, hi], localDifferences=[d_lo,d_hi],
                          tickets=[list(a[2:5]), list(b[2:5])],
                          issueAndReceiptCredits=[list(a[:2]), list(b[:2])],
                          issueAndReceiptEntries=[list(a[5:]),list(b[5:])]))
    assert path[-1] == path[0]
    assert owed.keys() == earned.keys()
    extra = []
    for home in sorted(owed):
        l,r = owed[home]
        x,y = earned[home]
        assert l <= x < y <= r
        if l < x:
            extra.append([home,l,x])
        if y < r:
            extra.append([home,y,r])
    assert len(extra) == expected.count(2)
    for home, (l,r) in owed_pages.items():
        x,y=earned_pages[home]
        assert l < x < y < r
    return dict(edges=edges, uncancelledLocalIntervals=extra,
                entryIntervals={h:[earned_pages[h],owed_pages[h]] for h in sorted(owed_pages)})


def check(rim):
    survey = rim.parent.parent
    parent = run_path(str(survey / "paired_gain/read.py"))
    _, sites, cuts, gates, *_ = next(r for r in parent["survey"]["cases"]()
                                     if r[0] == "1500/0/baseline")
    inside = cuts[8][0]
    raw = load(rim / "books.json.gz")["balanced"]
    prior = load(survey / "books.json.gz")
    assert len(inside) == 145 and len(gates) == 40 and len(raw) == 9
    arms, summaries = {}, {}
    for key, row in raw.items():
        arm, mask, mode = key.split("/")
        older = prior[f"1500/{mask}/{arm}"]
        assert row["reportCredits"] == older["reportCredits"]
        assert all(s == older["startOrdinals"][h] for h,s in row["starts"].items())
        assert all(c == older["startCredits"][h] for h,c in row["credits"].items())
        hist, dates, doors, offsets = arms[key] = read_window(row, sites, inside, gates, mode)
        total = first_moment(hist)
        summary = dict(visits=total, secondFactorial=first_moment(hist,2),
                       pathLengths=dict(sorted(hist.items())), originCoefficients=offsets)
        if mode != "shutter":
            local = clock_coeffs(dates["credit"])
            edge = edge_coeffs(doors)
            assert total == 435 and len(edge) == 246
            # Interior relay issues immediately follow their receipts in receipt credit.
            edge_dates = Counter()
            for (h,j),(sent,got,*_) in doors.items():
                edge_dates[h,sent] -= 1
                edge_dates[j,got] += 1
            assert edge_dates == dates["credit"]
            assert sum(map(sum,edge.values())) == sum(local.values())
            summary.update(endpointCreditSum=sum(local.values()), equalGainNegativePairs=sum(
                sum(c) < 0 for c in edge.values()))
        summaries[key] = summary

    delta, weighted = {}, {}
    for mode in ("open", "reverse"):
        before, after = (arms[f"annulus/{m}/{mode}"] for m in (10,11))
        delta[mode] = {kind: signed_dates(before[1][kind],after[1][kind])
                       for kind in ("credit","entry")}
        base, moved = (edge_coeffs(x[2]) for x in (before,after))
        changes = [[i,j,v[0]-base[i,j][0],v[1]-base[i,j][1]] for (i,j),v in sorted(moved.items())
                   if v != base[i,j]]
        weighted[mode] = changes
    assert delta["open"] == {"credit": [], "entry": []}
    assert delta["reverse"]["credit"] == [[209,2034,1],[209,2035,-1],[215,1672,-1],[215,1673,1]]
    assert delta["reverse"]["entry"] == [[209,4087,2],[209,4088,-2],[215,3374,-1],
                                         [215,3376,-1],[215,3377,2]]
    assert weighted["open"] == [[0,3,0,-2],[3,10,2,-1],[10,25,1,0]]
    assert len(weighted["reverse"]) == 35

    before, after = (arms[f"annulus/{m}/reverse"][0] for m in (10,11))
    assert first_moment(after,2) - first_moment(before,2) == 1992
    def change(t):
        return sum((after[k]-before[k])*t**k for k in after.keys() | before.keys())/57
    lo,hi = change(Fraction(9,10)),change(Fraction(99,100))
    assert lo < 0 < hi

    paths = {}
    for m in (10,11):
        words = [bytes.fromhex(raw[f"annulus/{m}/{mode}"]["words"]["47"])
                 for mode in ("open","reverse")]
        assert words[0][:1] == words[1][:1] and words[0][1] != words[1][1]
        keys = [f"annulus/{m}/{mode}" for mode in ("open","open","open","open","reverse","reverse")]
        paths[f"fixed{m}"] = check_cycle(arms,[13,4,15,30,47,26,13],keys,[2,2,1,1,1,1])
    keys = [f"annulus/{m}/reverse" for m in (11,11,11,10,10,10)]
    paths["pairedReverse"] = check_cycle(arms,[14,29,48,73,50,31,14],keys,[2,2,1,2,2,1])
    assert paths["fixed10"]["uncancelledLocalIntervals"] == paths["fixed11"]["uncancelledLocalIntervals"] == [
        [4,2176,2177], [13,2411,2412]]
    assert paths["pairedReverse"]["uncancelledLocalIntervals"] == [
        [14,1989,1990],[29,1986,1987],[50,1801,1802],[73,1842,1843]]
    def lower_holds(w,twos):
        return (2-w)**twos * (1-w)**(6-twos) > (1+w)**6
    assert lower_holds(Fraction(12,100),2) and not lower_holds(Fraction(13,100),2)
    assert lower_holds(Fraction(28,100),4) and not lower_holds(Fraction(29,100),4)
    return dict(arms=summaries, sourceDifferences=delta, perEdgeChanges=weighted,
                postprocessedMark={str(q):round(float(v),12) for q,v in [(0.90,lo),(0.99,hi)]},
                rateCycleReceipts=paths)


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("--rim", type=Path, default=HERE.parent)
    cli.add_argument("--record", action="store_true")
    args = cli.parse_args()
    if not __debug__:
        cli.error("Enable assertions.")
    encoded = json.dumps(check(args.rim.resolve()),sort_keys=True,indent=2)+"\n"
    archive = HERE / "readings.json"
    if args.record:
        archive.write_text(encoded)
    assert archive.read_text() == encoded
    print("Verified nine sweeps, paired clock events, all intact contact pairs and three rate cycles.")
