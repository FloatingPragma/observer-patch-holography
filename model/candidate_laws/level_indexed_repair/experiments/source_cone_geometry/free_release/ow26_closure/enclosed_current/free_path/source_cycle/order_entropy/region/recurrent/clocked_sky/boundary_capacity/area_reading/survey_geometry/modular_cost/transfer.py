"""Apply the clock-33 modular price to each possible exterior clock and inner leaf."""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
M = run_path(str(HERE/"read.py"))
G, QUERY = M["G"],M["QUERY"]
LEAVES = G["LEAVES"]


def main():
    panel, moves, routes, states, last = QUERY["PLAN"]["census"]()
    levels = {(0,0,0):7, (1,0,0):10, (1,1,0):3, (1,0,1):2}
    @lru_cache(None)
    def measurements(payer,end,closing):
        gate,side = end
        row = G["signed_spokes"](panel,[([payer],end,closing)],target=gate)[side,payer]
        j = LEAVES.index(gate)
        out = []
        for i,inner in enumerate(LEAVES):
            if inner == gate:
                continue
            k = 3 - i - j
            sign = (row[i][i]+row[i][k],row[j][i],row[j][k])
            out.append(((gate,side,inner),(closing[0],closing[i+1]),levels[sign]))
        return out
    reference = defaultdict(Counter)
    for s in states:
        for payer in G["SITES"]:
            end = routes[s,payer][0][-1]
            for cut,label,_ in measurements(payer,end,last[moves[s][payer]]):
                reference[cut][label] += 1
    assert len(reference) == 12 and all(c.total()==36 for c in reference.values())
    archives = QUERY["read_book"](HERE/"books.json.gz")
    warm = len(QUERY["PLAN"]["F"]["F"]["LAB"]["WARM"])
    checks = 0
    for bank in archives.values():
        records = list(G["routes"](panel,bank["ordinary"]))[warm:]
        for route,end,closing in records:
            for cut,label,count in measurements(route[0],end,closing):
                assert reference[cut][label] == count
                checks += 1
    base = archives["balanced/original"]["ordinary"]
    cuts = list(QUERY["slices"](base))[warm:]
    records = list(G["routes"](panel,base))[warm:]
    period = len(cuts)//2
    times, periods = Counter(),Counter()
    dates = defaultdict(list)
    for j, ((_,end,closing),science) in enumerate(zip(records,cuts,strict=True)):
        for i,g in enumerate(LEAVES):
            n = sum(op>=3 for op in science[i+1])
            times[g] += n
            if j < period:
                periods[g] += n
        gate,side = end
        for inner in LEAVES:
            if gate != inner:
                cut = (gate,side,inner)
                x = (closing[0],closing[LEAVES.index(inner)+1])
                dates[cut,x].append(times[gate])
                dates[cut,None].append(times[gate])
    for cut,table in reference.items():
        ticks = periods[cut[0]]
        unit = M["mean_return"](dates[cut,None],ticks)
        for x,count in table.items():
            assert M["mean_return"](dates[cut,x],ticks)/unit == Q(36,count)
    print(len(reference),"choices of gate, numbered outlet and inner leaf;",
          checks,"single-purchase price checks with one transferred dictionary.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
