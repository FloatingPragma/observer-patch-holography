"""Locate paid marks between named contacts in the order recovered from matched journals."""
from collections import defaultdict
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
F = run_path(str(HERE / "forecast.py"))


def causality(panel, tapes):
    """A local page precedes the next page. A signed issue precedes its matching receipt."""
    sends, returns, successors = defaultdict(list), defaultdict(list), defaultdict(list)
    for u,tape in zip(panel["sites"],tapes,strict=True):
        for page,op in enumerate(tape):
            event = (u,page)
            if page:
                successors[u,page-1].append(event)
            if op < 3:
                v = panel["doors"][str(u)][op]
                if v != panel["sink"]:
                    sends[u,v].append(event)
            else:
                v = panel["incoming"][str(u)][op-3]
                returns[v,u].append(event)
    assert sends.keys() == returns.keys()
    for key,events in sends.items():
        for a,b in zip(events,returns[key],strict=True):
            successors[a].append(b)
    return sends, returns, successors


def after(graph,event):
    reached = set()
    pending = list(graph[event])
    while pending:
        nxt = pending.pop()
        if nxt not in reached:
            reached.add(nxt)
            pending.extend(graph[nxt])
    assert event not in reached
    return reached


def observation(panel,tapes,target):
    sends,returns,graph = causality(panel,tapes)
    issue = sends[0,target][0]
    arrival = returns[0,target][0]
    reply = sends[target,0][0]
    end = returns[target,0][0]
    assert issue[0] == 0 and arrival == (target,0) and reply == (target,1)
    assert arrival in after(graph,issue) and reply in after(graph,arrival) and end in after(graph,reply)
    between = {e for e in after(graph,issue) if end in after(graph,e)}
    turn = {e for e in after(graph,arrival) if reply in after(graph,e)}
    assert not turn
    credits = {(u,j) for u,tape in zip(panel["sites"],tapes,strict=True)
               for j,op in enumerate(tape) if op >= 3}
    third = sorted(v for v in between & credits if v[0] not in (0,target))
    span = sum(op>=3 for op in tapes[0][issue[1]+1:end[1]+1])
    for peer in third:
        assert peer not in after(graph,arrival) and arrival not in after(graph,peer)
        assert peer not in after(graph,reply) and reply not in after(graph,peer)
    return span,third


def main():
    data = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
    assert len(data)==8
    for name,door,donor,i,panel,hands,amount,common in F["cases"]():
        record = data[f"{name}/{door}/{donor}"]
        assert record["index"]==i
        original = F["Q"]["read_book"](F["AREA"] / f"{name}-books.json.gz")
        warm = len(F["Q"]["PLAN"]["F"]["F"]["LAB"]["WARM"])
        ref_science = list(F["Q"]["slices"](original))[warm+i]
        assert record["science"] == [w.hex() for w in ref_science]
        target = (33,7)[door]
        for arm,exposures in (("serial",[1]*amount),("batch",[amount])):
            reading = record[arm]
            payments = [tuple(bytes.fromhex(s) for s in frame) for frame in reading["payments"]]
            pred,priorities = F["predict"](panel,hands,exposures)
            assert payments == pred and tuple(reading["next"])==priorities and reading["grants"]==exposures
            if arm == "serial":
                assert payments[0] == common[5]
            measured = observation(panel,payments[0],target)
            assert measured == ((1,[]) if arm=="serial" else (2,[(65,0)]))
            if arm == "batch":
                # Read every initially issued ray, including the first-priority 65 control.
                expected = {0:{33:2,7:3,65:1},1:{7:2,65:1}}[door]
                for v,expected_span in expected.items():
                    span, interior = observation(panel,payments[0],v)
                    assert span == expected_span <= 1 + panel["incoming"]["0"].index(v)
                    assert interior == ([] if v==65 else [(65,0)])
        assert record["batch"]["next"]==record["serial"]["next"]
        print(name,"outlet",door,"donor",donor,"target",target,"serial 1 tick, bundled 2;",
              "one interior credit at 65, zero inside the turning leaf's interval.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
