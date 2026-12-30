"""Apply the two frozen clocks to all signed trials after changing the source purchase."""

from collections import Counter, defaultdict
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
P = run_path(str(HERE / "protocol.py"))
RANGES = run_path(str(HERE.parent / "ranges.py"))
HELD = RANGES["HELD"]
OLD = HELD["MODEL"]["WITNESS"][2:]
NEW = RANGES["WEIGHTS"]


def verified():
    base = P["BASE"]["BASE"]
    close = HELD["CHECK"]["tickets"]
    data = HELD["BASE"]["records"](HERE / "books.json.gz")
    sink = data["sink"]
    training = base["load_file"](P["BASE"]["FREE"] / "training.json.gz")["202/1477"]
    roster = {int(k): v for k, v in training["roster"].items()}
    for u, doors in data["roster"].items():
        assert int(u) not in roster or roster[int(u)] == doors
        roster[int(u)] = doors
    assert data["bids"].keys().isdisjoint(training["bids"])
    surveys = {"bids": training["bids"] | data["bids"]}
    cold, _ = base["starting_survey"](surveys, roster, sink)
    assert set(map(int, data["panels"])) == set(P["BUDGETS"])
    for q in P["BUDGETS"]:
        panel = data["panels"][str(q)]
        # The collector has no observer book. Every other directed source
        # issue must have a receipt. Check the opening and every local debit.
        flow, _ = base["tickets"](panel["source"], roster, sink)
        stock = cold.copy()
        stock[5] += q
        for key, tape in panel["source"].items():
            home = int(key)
            for opcode in bytes.fromhex(tape):
                if opcode < 3:
                    assert stock[home] >= 2
                    stock[home] -= 1
                else:
                    stock[home] += 1
        numbered_exits = [(int(u), page, op)
                          for u, word in panel["source"].items()
                          for page, op in enumerate(bytes.fromhex(word), 1)
                          if op < 3 and roster[int(u)][0][op] == sink]
        assert numbered_exits == ([(229, 3, 1)] if q == 128 else [])
        exits = sum(n for (u, v), n in flow.items() if v == sink)
        assert len(numbered_exits) == exits
        assert sum(stock.values()) == sum(cold.values()) + q - exits
        assert set(stock.values()) <= {0,1}
        close({"books": panel["baseline"], "grants": {"9": [[0,1]]}}, stock, roster, sink)
        flight, cuts = P["cuts"](panel["baseline"], roster, sink)
        expected = {f"{k}/{amount}" for k in cuts for amount in (1,4)}
        assert panel["trials"].keys() == expected
        trials = []
        for key, (home, prefix) in cuts.items():
            for amount in (1, 4):
                name = f"{key}/{amount}"
                rec = panel["trials"][name]
                assert rec["grants"] == {"9": [[0,1]], str(home): [[len(prefix),amount]]}
                assert bytes.fromhex(rec["books"][str(home)])[:len(prefix)] == bytes(prefix)
                pay, receive = close(rec, stock, roster, sink)
                trials.append((name, rec["books"], pay, receive))
        yield q, flight, (sum(flow.values()), exits), trials


def report():
    known_clocks, known_orders = defaultdict(set), defaultdict(set)
    pooled = {k: [] for k in ("old", "new")}
    failed = defaultdict(list)
    signatures = defaultdict(dict)
    all_receipts = 0
    for q, flight, paid_source, trials in verified():
        hits = Counter()
        seen_clocks = set()
        for name, books, pay, receive in trials:
            words = tuple(books.get(str(u), "") for u in (35,18))
            pages = tuple(bytes.fromhex(t) for t in words)
            key = (q, name)
            all_receipts += len(pay)
            if key == (100, "18/2/4"):
                # The second and fourth sends precede page 6 and follow page 15.
                # Paired arrival events at 35 identify the two reported payments.
                assert [pay[18,35,j][0] for j in (2,4)] == [5,16]
                assert [receive[18,35,j][0] for j in (2,4)] == [3,11]
                assert all(pages[1][i-1] >= 3 for i in (6,15))
                assert sum(NEW[6+op] for op in pages[1][6:15]) == 19
                assert sum(NEW[op] for op in pages[0][3:11]) == 18
            seen_clocks.add(words)
            known_clocks[words].add(key)
            edges = frozenset(HELD["MODEL"]["PROP"]["anchor_comparisons"](books,pay,receive))
            known_orders[words, edges].add(key)
            if q in (97, 98):
                signatures[q][name] = (words, edges, books)
            repeats = [sum(op >= 3 for op in tape) for tape in pages]
            hits["both_revisited"] += min(repeats) >= 2
            hits["both_directions_twice"] += all(
                sum(e[:2] == pair for e in pay) >= 2 for pair in ((35,18),(18,35)))
            for tag, weights in (("old", OLD), ("new", NEW)):
                rows = RANGES["projected"](key, books, pay, receive, weights)
                pooled[tag].append(rows)
                if all(a+b+k > 0 for (a,b),(k,_) in rows.items()):
                    hits[tag] += 1
                else:
                    failed[tag].append(key)
        print(f"q={q}: source issues/collector exits {paid_source}; baseline length {len(flight)-1}; "
              f"{len(trials)} exposures; old/new pass {hits['old']}/{hits['new']}; "
              f"both homes have two receipts {hits['both_revisited']}; at least two trips "
              f"each direction {hits['both_directions_twice']}; unique endpoint books {len(seen_clocks)}.")
    assert len(pooled["new"]) == 120 and all_receipts == 13152
    assert len(failed["old"]) == 36 and len(failed["new"]) == 17
    assert all(key.endswith("/4") for keys in failed.values() for _,key in keys)
    assert signatures[97].keys() == signatures[98].keys()
    assert len(signatures[97]) == 36
    assert all(item[:2] == signatures[98][k][:2] for k,item in signatures[97].items())
    assert sum(item[2] != signatures[98][k][2] for k,item in signatures[97].items()) == 10
    print("All 36 corresponding q97/98 endpoint comparisons agree; full books elsewhere differ in 10.")
    print("At q100/18/2/4, reverse payments #2 and #4 were sent >19 units apart and "
          "were received 18 units apart on the second clock calibration.")
    for tag, rows in pooled.items():
        lo, hi, invalid, *_ = HELD["MODEL"]["PROP"]["round_trip"](rows)
        assert invalid
        print(tag, len(rows)-len(failed[tag]), "of", len(rows),
              "compatible with x=y=1; no positive constant directional delays fit all cases.")
    for name, groups in (("endpoint books", known_clocks), ("endpoint books and anchor order", known_orders)):
        shared = [xs for xs in groups.values() if len({q for q, _ in xs}) > 1]
        print(name, len(groups), "distinct;", len(shared), "sets shared between budgets;",
              sum(map(len, shared)), "exposures in those shared sets.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    report()
