"""Compare byte-additive and history-dependent clock calibrations on the same books."""

from collections import defaultdict
from fractions import Fraction as F
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE.parent / "transfer.py"))
RADAR = LAB["RADAR"]
PREFIX = LAB["PREFIX"]
STATIONS = (LAB["H"], LAB["T"], LAB["X"])
BRACKET = (F(1243, 10000), F(1244, 10000))


def prefixes(rows, chart, edge):
    """Give every endpoint its station, complete local byte prefix and receipt index."""
    site, halves, _ = PREFIX["streams"](rows, chart, edge)
    entries = (
        (int(home), word)
        for row in rows
        for home, words in row["words"].items()
        for word in bytes.fromhex(words)
    )
    journals = defaultdict(bytes)
    nodes = {}
    for node, (home, word) in enumerate(entries):
        h, ticket, received, index = site[node]
        assert home == h and received == (word % 8 >= 3)
        assert halves[ticket]["receive" if received else "send"] == (node, word // 8)
        journals[h] += bytes([word])
        nodes[node] = (h, journals[h], received, index)
    assert nodes.keys() == site.keys()
    return nodes, halves


def return_prefix(panel, arm, sequence, volley):
    run = panel["trials"][arm]["continuation"]
    if sequence is not None:
        run = run[sequence]
    edge = tuple(run["edge"])
    rows = run["rounds"]["on_reply"][:volley]
    trial = panel["trials"][arm]
    assert len(rows) == volley and all(
        row["returned"] and row["bids"] == trial["opening_bids"]
        and not any(row["words"].get(str(h)) for h in panel["sources"])
        for row in rows
    )
    nodes, halves = prefixes(rows, panel["roster"], edge)
    selected = RADAR["echo_tickets"](rows, panel["roster"], edge)
    (reply,) = [t for t in selected if t[0] == volley - 1 and t[1:3] == edge[::-1]]
    return tuple(nodes[halves[reply][key][0]][1] for key in ("send", "receive"))


def additive_test(original, ht, hx):
    # Oldest first. Dates just before the terminal entry omit its price on both sides.
    for arm in ("blank", "direct"):
        short = return_prefix(hx, arm, "6", 1)
        long = return_prefix(hx, arm, "8", 1)
        assert short == (bytes.fromhex("03 00 03 01"), bytes.fromhex("00 01 02 00 01 04 05"))
        assert long[0] == short[0]
        assert long[1] == short[1][:-2] + bytes([2]) + short[1][-2:]
        ht_short = return_prefix(original, arm, None, 1)
        ht_long = return_prefix(ht, arm, "9", 1)
        assert ht_short[0] == ht_long[0]
        assert ht_long[1] == ht_short[1][:-1] + bytes([2]) + ht_short[1][-1:]
    long = return_prefix(original, "C3", None, 2)
    short = return_prefix(ht, "C3", "6+3", 2)
    assert long[0] == short[0]
    assert long[1] == short[1][:-1] + bytes([0x3A]) + short[1][-1:]


def original_programmes(panels, arms=("C3", "blank", "direct")):
    return [case for arm in arms for case in LAB["programmes"](*panels, arm)]


def reverse_programmes(panel, budget, arms=("C3", "blank", "direct")):
    runs = []
    for arm in arms:
        trial = panel["trials"][arm]
        for tag, sequence in trial["continuation"].items():
            if tag.split("-")[-1] != str(budget):
                continue
            rows = []
            for row in sequence["rounds"]["on_reply"]:
                if (not row["returned"] or row["bids"] != trial["opening_bids"]
                        or any(row["words"].get(str(h)) for h in panel["sources"])):
                    break
                rows.append(row)
            if rows:
                runs.append((rows, panel["roster"], tuple(sequence["edge"]), trial["formation"]))
    return runs


def merged_graph(runs):
    """Join only the three named observers' identical local prefixes across preparations."""
    parents, fixed_h, legs = defaultdict(set), {}, set()
    endpoint_occurrences = []
    for shot, (rows, chart, edge, formation) in enumerate(runs):
        cases = [{"words": formation}, *rows]
        _, _, _, order, _ = PREFIX["R"]["clock_order"](cases, chart, edge)
        nodes, halves = prefixes(cases, chart, edge)
        labels = {}
        for node, (home, history, received, index) in nodes.items():
            named = home % 1_000_000 in STATIONS
            key = (home, history) if named else ("other", shot, node)
            labels[node] = key
            if home % 1_000_000 == LAB["H"] and received:
                assert fixed_h.setdefault(key, index) == index
        for node, earlier in order.items():
            parents[labels[node]].update(labels[k] for k in earlier)
        for frame, u, v, n in RADAR["echo_tickets"](rows, chart, edge):
            ends = halves[frame + 1, u, v, n]
            send, hear = (labels[ends[name][0]] for name in ("send", "receive"))
            legs.add((send, hear, any(h % 1_000_000 == LAB["X"] for h in edge)))
            endpoint_occurrences.extend((send, hear))
    return parents, fixed_h, legs, endpoint_occurrences


def date_prefixes(graph, dx, frozen=None, keep_h=True):
    parents, fixed_h, legs, _ = graph
    keys = {key: i for i, key in enumerate(parents)}
    zero = len(keys)
    gap = F(1, 100_000)
    # Each triple demands that the second date exceed the first by at least w.
    bounds = [(keys[p], keys[u], gap) for u in keys for p in parents[u]]
    for s, t, second_baseline in legs:
        d = dx if second_baseline else F(1, 8)
        bounds.extend(((keys[s], keys[t], d), (keys[t], keys[s], -d)))
    dates_to_keep = list(fixed_h.items()) if keep_h else []
    if frozen:
        dates_to_keep.extend(frozen.items())
    for key, count in dates_to_keep:
        bounds.extend(((zero, keys[key], count), (keys[key], zero, -count)))
    dates = [F(0)] * (len(keys) + 1)
    for _ in dates:
        changed = False
        for u, v, w in bounds:
            if dates[v] < dates[u] + w:
                dates[v] = dates[u] + w
                changed = True
        if not changed:
            break
    assert all(dates[v] - dates[u] >= w for u, v, w in bounds)
    return {k: dates[v] - dates[zero] for k, v in keys.items()}


def first_receipt_test(original):
    for arm in ("C3", "blank", "direct"):
        run = original["trials"][arm]["continuation"]
        rows, chart, edge = run["rounds"]["on_reply"], original["roster"], tuple(run["edge"])
        assert not original["trials"][arm]["formation"].get(str(edge[1]))
        nodes, _ = prefixes(rows, chart, edge)
        (first,) = [hist for h, hist, recv, idx in nodes.values() if h == edge[1] and recv and idx == 1]
        assert first == bytes([3])
        order = PREFIX["R"]["clock_order"](rows, chart, edge)
        lo, hi, bad, *_ = PREFIX["R"]["band"](order, 0, 2)
        assert bad is None
        if arm == "C3":
            assert dict(order[0][1])[2] >= 1 and hi == 1  # H1<T2, q<1
        else:
            assert dict(order[0][0])[1] >= 2 and lo == 1  # T2<H1, q>1


def check_reverse_witness(original, reverse):
    # T's identical first local byte precedes H's first receipt in the original
    # control. When X calls, H issues to bystander T after H's second receipt.
    for arm in ("blank", "direct"):
        sender, hear = return_prefix(original, arm, None, 1)
        assert sender == bytes.fromhex("03 00 03 01") and hear == bytes.fromhex("00 01 02 00 01 04")
        run = reverse["trials"][arm]["continuation"]["788045-8"]
        (row,) = run["rounds"]["on_reply"][:1]
        edge = tuple(run["edge"])
        assert row["returned"] and row["bids"] == reverse["trials"][arm]["opening_bids"]
        assert not any(row["words"].get(str(h)) for h in reverse["sources"])
        nodes, transfers = prefixes([row], reverse["roster"], edge)
        pair = [
            (nodes[ends["send"][0]], nodes[ends["receive"][0]])
            for (_, u, v, _), ends in transfers.items()
            if v is not None and (u % 1_000_000, v % 1_000_000) == (LAB["H"], LAB["T"])
        ]
        [(send, arrival)] = pair
        assert send[1:] == (bytes.fromhex("05 05 00"), False, 2)
        assert arrival[1:] == (bytes([3]), True, 1)


def familiar(earlier, later):
    previous = {k for k in earlier[0] if len(k) == 2}
    words = {k for k in later[0] if len(k) == 2}
    visits = later[3]
    return len(previous & words), len(words), sum(k in previous for k in visits), len(visits)


def main():
    original = LAB["LOAD"](RADAR["PREFIX_FILE"].parent.parent / "same_source/books.json.gz")
    ht = LAB["LOAD"](HERE.parent / "books.json.gz")
    hx = LAB["LOAD"](HERE.parent / "second_baseline/books.json.gz")
    assert BRACKET[0] ** 2 < F(95, 6144) < BRACKET[1] ** 2
    for width in ("14", "18"):
        panels = (original[width], ht[width], hx[width])
        additive_test(*panels)
        first_receipt_test(panels[0])
        reverse = LAB["LOAD"](HERE.parent / "reverse/books.json.gz")[width]
        check_reverse_witness(panels[0], reverse)
        old = original_programmes(panels)
        six, eight = (reverse_programmes(reverse, b) for b in (6, 8))
        assert (len(old), len(six), len(eight)) == (20, 3, 5)
        assert [sum(len(r[0]) for r in runs) for runs in (old, six, eight)] == [35, 4, 6]
        base, train, held = (merged_graph(runs) for runs in (old, old + six, eight))
        assert len(base[0]) == 769
        assert familiar(base, merged_graph(six)) == (2, 31, 0, 16)
        assert familiar(train, held) == (33, 49, 16, 24)
        formed = original_programmes(panels, ("C3",))
        formed += reverse_programmes(reverse, 6, ("C3",)) + reverse_programmes(reverse, 8, ("C3",))
        full = merged_graph(old + six + eight)
        for d in BRACKET:
            dates = date_prefixes(base, d)
            frozen = {k: v for k, v in dates.items() if len(k) == 2}
            assert len(frozen) == 102
            extended = date_prefixes(train, d, frozen=frozen)
            assert all(extended[k] == v for k, v in frozen.items())
            for suffix, byte, expected in ((LAB["H"], 0, 0), (LAB["T"], 3, F(1, 8))):
                assert [v for k, v in frozen.items() if k[0] % 1_000_000 == suffix
                        and k[1] == bytes([byte])] == [expected]
            date_prefixes(merged_graph(formed), d)
            # Allow H's intervals to depend on the full signed history as well.
            date_prefixes(full, d, keep_h=False)
        print(f"Width {width}: additive and constant-period tests passed. "
              "All 102 original named prefix dates survived reverse six. "
              "Held reverse eight excludes a common passive T date at fixed H gauge.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
