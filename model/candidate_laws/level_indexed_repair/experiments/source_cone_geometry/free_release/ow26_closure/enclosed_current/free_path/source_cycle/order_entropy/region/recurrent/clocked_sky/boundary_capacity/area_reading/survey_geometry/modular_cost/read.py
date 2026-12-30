"""Measure regional modular cost on a clock and test its oriented path representation."""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from math import log, sqrt
from pathlib import Path
from runpy import run_path
import json

HERE = Path(__file__).resolve().parent
FUNDS = run_path(str(HERE.parents[1]/"common_receipts/funded_interval/read.py"))
QUERY = FUNDS["QUERY"]
G = QUERY["GEOMETRY"]
B = run_path(str(HERE.parent/"balance.py"))


def per_event(panel):
    @lru_cache(maxsize=216)
    def read(payer, terminal, closing):
        signed = G["signed_spokes"](panel,[([payer],terminal,closing)])[terminal[1],payer]
        return signed[0][0]+signed[0][2], signed[1][0], signed[1][2]
    return read


def finite_check(panel, moves, paths, states, last, work):
    cells = {0:Counter(),1:Counter()}
    bands = {(0,0,0):7,(1,0,0):10,(1,1,0):3,(1,0,1):2}
    cost_by_pair, unsigned = {}, defaultdict(set)
    for s in states:
        for payer in G["SITES"]:
            end = paths[s,payer][0][-1]
            if end[0] != 33:
                continue
            closing = last[moves[s][payer]]
            count = bands[work(payer,end,closing)]
            pair = closing[:2]
            assert cost_by_pair.setdefault(pair,count) == count
            cells[end[1]][pair] += 1
            unsigned[payer,G["bond_mask"](closing,panel)].add(count)
    assert cells[0] == cells[1] == cost_by_pair and sum(cost_by_pair.values()) == 36
    assert unsigned[33,5] == {2,3}
    return {x:Q(n,36) for x,n in cost_by_pair.items()}


def mean_return(dates, cycle_ticks):
    """Every next event for the first complete circuit is present in the book."""
    half = len(dates)//2
    assert half > 0 and 2*half == len(dates)
    assert all(dates[i+half]-dates[i] == cycle_ticks for i in range(half))
    return Q(sum(dates[i+1]-dates[i] for i in range(half)),half)


def credits_at_33(cuts):
    return sum(op >= 3 for cut in cuts for op in cut[2])


def read_arm(panel, archive, plan, order, work):
    warm = len(QUERY["PLAN"]["F"]["F"]["LAB"]["WARM"])
    regular, surveyed = archive["ordinary"],archive["surveyed"]
    clean = list(QUERY["slices"](regular))
    shots = list(QUERY["slices"](surveyed))
    signed = list(G["routes"](panel,regular))[warm:]
    payers = plan[order]
    length = len(payers)
    assert len(signed) == length*2 and signed[:length] == signed[length:]
    assert [r[0][0] for r in signed[:length]] == payers
    assert len(shots) == warm+6+7*2*length
    dates = [defaultdict(list),defaultdict(list)]
    now = [credits_at_33(clean[:warm]),credits_at_33(shots[:warm+6])]
    ticks = [0,0]
    local = {0:Counter(),1:Counter()}
    readings = {0:Counter(),1:Counter()}
    before = b"".join(cut[0] for cut in shots[warm:warm+6])
    for j, entry in enumerate(signed):
        start = warm+6+7*j
        science, probe = shots[start],shots[start+1:start+7]
        after = b"".join(cut[0] for cut in probe)
        assert science == clean[warm+j]
        inferred = FUNDS["decode"](panel,before,science[0],after)
        assert FUNDS["single"](panel,before,inferred) == entry
        before = after
        payer, end, closing = entry[0][0],entry[1],entry[2]
        inc = credits_at_33([science])
        for h in range(2):
            now[h] += inc
            if end[0] == 33:
                dates[h][end[1],closing[:2]].append(now[h])
                dates[h][end[1],None].append(now[h])
        if j < length and end[0] == 33:
            local[end[1]][closing[:2]] += 1
            readings[end[1]][work(payer,end,closing)] += 1
        extra = credits_at_33(probe)
        assert extra == 3
        now[1] += extra
        if j < length:
            ticks[0] += inc
            ticks[1] += inc+extra
    costs = {}
    for side, counts in local.items():
        assert [counts[i//3,i%3] for i in range(9)] == plan[order+"_counts"][side]
        for x,n in counts.items():
            prices = [mean_return(d[side,x],t)/mean_return(d[side,None],t) for d,t in zip(dates,ticks,strict=True)]
            assert prices[0] == prices[1] == Q(counts.total(),n)
            costs[side,x] = prices[0]
    areas = G["signed_spokes"](panel,signed[:length])
    for side in (0,1):
        bonds = Counter((route[0],G["bond_mask"](closing,panel))
                        for route,end,closing in signed[:length] if end==(33,side))
        G["source_resolved"](bonds,areas)
    return signed[:length],local,readings,costs,ticks


def main():
    panel,moves,paths,states,last = QUERY["PLAN"]["census"]()
    work = per_event(panel)
    reference = finite_check(panel,moves,paths,states,last,work)
    plans = json.loads((HERE/"forecast.json").read_text())
    banks = QUERY["read_book"](HERE/"books.json.gz")
    arms = {k:read_arm(panel,v,plans[k.split("/")[0]],k.split("/")[1],work) for k,v in banks.items()}
    base = arms["balanced/original"]
    weights = (log(7/10),log(10/3),log(5))
    for x, p in reference.items():
        assert all(base[3][side,x] == 1/p for side in (0,1))
    for name, (records, local, readings, _, ticks) in arms.items():
        for side,counts in local.items():
            n = counts.total()
            probs = {x: Q(k,n) for x,k in counts.items()}
            expected = sum((k/n)*(log(36/7)+sum(a*b for a,b in zip(coords,weights,strict=True)))
                           for coords,k in readings[side].items())
            observed = sum(float(p)*log(base[3][side,x]) for x,p in probs.items())
            assert abs(observed-expected)<1e-12
            kl = sum(float(p)*log(p/reference[x]) for x,p in probs.items())
            dh = -sum(float(p)*log(p) for p in probs.values()) + sum(float(p)*log(p) for p in reference.values())
            dk = expected - sum(float(p)*log(1/p) for p in reference.values())
            assert abs(dh - (dk-kl)) < 1e-12
            donor = Counter(route[0] for route,end,_ in records if end==(33,side))
            q7 = Q(donor[7],n)
            area_change = float(q7-Q(1,12))*(sqrt(B["A2"][1])-sqrt(B["A2"][3]))
            eta = (2/3)*log(10/7)/(sqrt(B["A2"][1])-sqrt(B["A2"][3]))
            assert abs(dk+eta*area_change)<1e-12
            print(name,side,"clock credits",ticks,"dK, dS, KL, dA",*[round(v,9) for v in (dk,dh,kl,area_change)])
    for family,plan in plans.items():
        original, exchanged = (arms[family+"/"+key] for key in ("original","exchanged"))
        i = plan["exchange_index"]
        a, b = original[0], exchanged[0]
        assert a[:i] == b[:i] and a[i+2:] == b[i+2:]
        assert sorted((r,m) for r,m,_ in a[i:i+2]) == sorted((r,m) for r,m,_ in b[i:i+2])
        assert a[i+1][2] == b[i+1][2] and original[2] == exchanged[2]
        assert G["signed_spokes"](panel,a) == G["signed_spokes"](panel,b)
        for side in (0,1):
            def distribution(data):
                return Counter((r[0],G["bond_mask"](x,panel)) for r,m,x in data if m==(33,side))
            assert distribution(a)==distribution(b)
    print("Each reference cost and held modular pairing passed on ordinary and queried banks.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
