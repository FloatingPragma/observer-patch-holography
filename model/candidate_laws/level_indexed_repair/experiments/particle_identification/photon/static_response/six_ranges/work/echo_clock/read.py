"""Use the original gravity period/echo readers on the gravity and optical receipts."""
from collections import Counter, defaultdict
from fractions import Fraction as F
from graphlib import TopologicalSorter
from pathlib import Path
from runpy import run_path
import gzip
import json

HERE = Path(__file__).resolve().parent
EXPERIMENTS = HERE.parents[5]
GRAVITY = (EXPERIMENTS / "source_cone_geometry/free_release/ow26_closure/retained_source"
           / "shell_balance/wake/reporter/prepaid/exterior/stationary/circuit/held/radar"
           / "release_range/radar/source_preserved/pulse_train")
ORDER = run_path(str(GRAVITY / "order/read.py"))
TIMING = run_path(str(GRAVITY / "order/prefix.py"))
WORK = run_path(str(HERE.parent / "read.py"))


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def dates(rows, chart, edge):
    clocks = defaultdict(int)
    lags, waits = [], []
    target = str(edge[1])
    for row in rows:
        _, lag = ORDER["TRAIN"]["read_round"](row["words"], chart, clocks, edge)
        assert row["returned"] == (lag is not None)
        lags.append(lag)
        tick = 0
        heard = None
        for byte in bytes.fromhex(row["words"].get(target, "")):
            op = byte & 7
            if op >= 3:
                tick += 1
                if heard is None and chart[target]["incoming"][op - 3] == edge[0]:
                    heard = tick
            elif heard is not None and chart[target]["doors"][op] == edge[0]:
                waits.append(tick - heard)
                break
        else:
            waits.append(None)
    return tuple(lags), tuple(waits)


def window(record, n):
    low, high, bad, _, below, above = ORDER["band"](record, 0, n)
    if bad is not None or (high is not None and high <= low):
        return None
    rate = (high + low)/2 if high is not None else low + 1
    left = max((i - rate*j for i, j in below), default=None)
    right = min((i - rate*j for i, j in above), default=None)
    if left is None:
        origin = 0 if right is None else right - 1
    else:
        origin = left + 1 if right is None else (left + right)/2
    ORDER["verify_extension"](record, 0, n, rate, origin)
    return low, high


def optical(panel):
    summaries = {}
    for k, rows in panel["trials"].items():
        _, a, b = k.split("/")
        edge = tuple(panel["sites"][int(x)] for x in (a, b))
        assert len(rows) == 3 and all(row["returned"] for row in rows)
        chart = panel["chart"]
        rec = ORDER["clock_order"](rows, chart, edge)
        summaries[k] = (*dates(rows, chart, edge), window(rec, 2), window(rec, 3))
    assert len(summaries) == 36
    return summaries


def tied_witness(rows, chart, edge, offset):
    # Gravity's instantaneous-payment convention, with an explicit offset.
    site, _, anchors = TIMING["streams"](rows, chart, edge)
    parents, last, receipt = defaultdict(dict), {}, {}
    for h, ticket, incoming, _ in site.values():
        links = parents[ticket]
        if h in last:
            links.setdefault(last[h], 0)
        if incoming:
            if h in receipt:
                links[receipt[h]] = 1
            receipt[h] = ticket
        last[h] = ticket
    topo = list(TopologicalSorter(parents).static_order())
    step = F(1, 2*(len(topo) + 1))
    assigned = {}
    for t in topo:
        earliest = max((assigned[k] + strict*step for k, strict in parents[t].items()), default=F(-10))
        if t in anchors:
            side, idx = anchors[t]
            assigned[t] = idx + side*offset
            assert assigned[t] >= earliest
        else:
            assigned[t] = earliest


def main():
    gravity = load(GRAVITY / "same_source/books.json.gz")
    for label in ("14", "18"):
        panel = gravity[label]
        for arm, trial in panel["trials"].items():
            run = trial["continuation"]
            edge, rows = tuple(run["edge"]), run["rounds"]["on_reply"]
            assert len(rows) == 2
            rec = ORDER["clock_order"](rows, panel["roster"], edge)
            formed = arm == "C3"
            assert dates(rows, panel["roster"], edge)[0] == ((2, 2) if formed else (1, 3))
            assert window(rec, 2) == ((F(1,2),1) if formed else (1,F(3,2)))

    small, held = load(HERE / "small.json.gz"), load(HERE / "held.json.gz")
    training, readings = optical(small), optical(held)
    assert training.keys() == readings.keys()
    hits = [sum(row[i] == readings[k][i] for k,row in training.items()) for i in range(4)]
    assert hits == [19, 36, 9, 13]
    assert sum(row == readings[k] for k,row in training.items()) == 6
    for panel, summary, is_small in ((small,training,True), (held,readings,False)):
        assert summary["near/0/1"] == ((1,2,2), (0,2,2), (F(1,2) if is_small else F(1,3), 1), None)
        assert summary["near/0/5"][:2] == ((2,3,3), (1,2,2))
        near = ORDER["clock_order"](panel["trials"]["near/0/1"], panel["chart"], tuple(panel["sites"][:2]))
        upper_witness = ORDER["band"](near,0,2)[3][1]
        assert upper_witness == (1,2,3,4)
        # Reuse the exact four dates of the gravity study against every optical panel.
        for k,rows in panel["trials"].items():
            _,i,j = k.split("/")
            clocks = tuple(panel["sites"][int(x)] for x in (i,j))
            cross, totals, *_ = ORDER["clock_order"](rows,panel["chart"],clocks)
            from_target, from_caller = map(dict,cross)
            assert totals[3][0] >= 4 and totals[3][1] >= 5
            assert not (from_caller.get(2,0) >= 1 and from_target.get(4,0) >= 5)
            assert not (from_target.get(1,0) >= 2 and from_caller.get(5,0) >= 4)
    forward, reverse = readings["far/0/1"], readings["far/1/0"]
    assert forward[2:] == ((F(2,3),F(3,2)), (F(4,5),1))
    assert reverse[2] == (F(1,2),1)
    assert (max(forward[2][0],1/reverse[2][1]),min(forward[2][1],1/reverse[2][0])) == (1,F(3,2))
    chart, sites = held["chart"], held["sites"]
    for key, n, expected, offset in [
        ("far/0/1",2,(F(2,3),F(3,2)),0), ("far/1/0",2,None,0),
        ("far/0/1",3,(F(4,5),1),-1), ("near/0/1",2,(F(1,3),1),-1)
    ]:
        _,i,j=key.split("/")
        edge = (sites[int(i)],sites[int(j)])
        rows = held["trials"][key][:n]
        actual = TIMING["joint"](rows, chart, edge, True)
        assert (actual[:2] if actual is not None else None) == expected
        tied_witness(rows, chart, edge, F(offset))

    static = load(HERE.parents[2] / "books.json.gz")
    assert held["sites"] == static["sites"][:12]
    survey = load(HERE.parent / "books.json.gz")["202"]
    for mount, numerator in (("near",189),("far",190),("one",191)):
        issues = [WORK["bought_issues"](survey[f"{mount}/96/{j}"],static) for j in range(6)]
        D = WORK["squared_ranges"](issues)
        assert D[0][1] == D[1][0] == numerator
    print("Gravity clock windows reproduced on both collars; 216 optical returns read on 36 panels per level.")
    print(f"Held: {hits[1]}/36 turnaround sequences, {hits[0]}/36 lag sequences, {hits[2]}/36 two-volley bands, "
          f"{hits[3]}/36 three-volley bands and 6/36 complete profiles.")
    print("Far P1/P0 is in (1,3/2) from both directions on the first two; the third forward requires (4/5,1).")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
