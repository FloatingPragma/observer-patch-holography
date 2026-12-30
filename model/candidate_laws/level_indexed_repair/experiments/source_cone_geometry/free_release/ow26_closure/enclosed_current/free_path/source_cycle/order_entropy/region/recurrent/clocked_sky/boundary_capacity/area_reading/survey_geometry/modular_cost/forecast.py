"""Freeze two local purchase exchanges on closed regional funding programs."""
from collections import Counter, deque
from pathlib import Path
from runpy import run_path
import json
import sys

HERE = Path(__file__).resolve().parent
Q = run_path(str(HERE.parents[1] / "common_receipts/forecast.py"))
SITES = Q["SITES"]
START = Q["F"]["F"]["LAB"]["START"]


def prefix_to(start, moves, goal):
    todo = deque([(start, [])])
    seen = {start}
    while todo:
        s, path = todo.popleft()
        if s == goal:
            return path
        for u in SITES:
            t = moves[s][u]
            if t not in seen:
                seen.add(t)
                todo.append((t,path+[u]))
    raise AssertionError("Opening is inaccessible")


def cycle(moves, states, prefix, weights):
    counts = Counter({(s,u):w for s in states for u,w in zip(SITES,weights,strict=True)})
    home = START
    for payer in prefix:
        counts[home,payer] -= 1
        assert counts[home,payer] >= 0
        home = moves[home][payer]
    remaining = {s:[u for u in reversed(SITES) for _ in range(counts[s,u])] for s in states}
    stack = [(home,None)]
    reverse = []
    while stack:
        s, _ = stack[-1]
        if remaining[s]:
            u = remaining[s].pop()
            stack.append((moves[s][u],u))
        else:
            reverse.append(stack.pop())
    return prefix + [u for _,u in reversed(reverse[:-1])]


def analyze(wallet, moves, routes, last):
    s = START
    grants, inside, closures = Counter(), {0:Counter(),1:Counter()}, []
    for u in wallet:
        grants[s,u] += 1
        m, d = routes[s,u][0][-1]
        s = moves[s][u]
        closures.append((m,d))
        if m == 33:
            x,y = last[s][:2]
            inside[d][3*x+y] += 1
    assert s == START
    return grants, [[inside[side][i] for i in range(9)] for side in (0,1)], closures


def forecast():
    _,moves,routes,states,last = Q["census"]()
    candidates = [s for s in states if last[s][:3] == (0,0,0)]
    visits = min((prefix_to(START,moves,s) for s in candidates),key=lambda x:(len(x),x))
    prefix = visits+[33,7]
    result = {}
    for arm, weights in (("balanced",(2,2,2,2)),("transfer",(2,3,2,1))):
        original = cycle(moves,states,prefix,weights)
        i = len(visits)
        changed = original.copy()
        changed[i:i+2] = [7,33]
        opening = START
        for u in visits:
            opening = moves[opening][u]
        assert routes[opening,7][0] == ((7,1),)
        assert routes[opening,33][0] == ((33,1),)
        census,base,marks = analyze(original,moves,routes,last)
        altered,held,other = analyze(changed,moves,routes,last)
        assert all(census[s,u] == w for s in states for u,w in zip(SITES,weights,strict=True))
        assert altered != census
        assert other == marks[:i]+list(reversed(marks[i:i+2]))+marks[i+2:]
        assert held[1] == [n-d for n,d in zip(base[1],(1,-1,0,0,0,0,0,0,0),strict=True)]
        assert base[0] == held[0]
        result[arm] = dict(original=original, exchanged=changed, exchange_index=i,
                           original_counts=base, exchanged_counts=held)
    return result


if __name__ == "__main__":
    data = forecast()
    raw = json.dumps(data,sort_keys=True,separators=(",",":"))+"\n"
    out = HERE/"forecast.json"
    if sys.argv[1:] == ["--record"]:
        with out.open("x") as stream:
            stream.write(raw)
    assert __debug__ and raw == out.read_text()
    for name, arm in data.items():
        print(name,"exchange index",arm["exchange_index"],"before/after",arm["original_counts"][1],arm["exchanged_counts"][1])
