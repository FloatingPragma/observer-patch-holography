"""Trace the origin of three terminal payments in signed local records."""

from collections import Counter
from itertools import combinations
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
WORK = run_path(str(HERE.parent / "read.py"))
PAIR = WORK["PARENT"]
load = WORK["load"]


def original():
    return load(PAIR["standard"]["PAIRED"] / "books.json.gz")


def eligible(original):
    sites, chart = original["sites"], original["chart"]
    controls = load(HERE.parents[1] / "controls.json.gz")
    selected = {}
    for key, (row, _) in controls.items():
        if not row:
            continue
        v = row["worker"]
        raw = bytes.fromhex(row["substitutes"][1].get(str(v), ""))
        if len(raw) == 2 and all(
            w < 3 and chart[str(sites[v])][0][w] in sites[:6] for w in raw
        ):
            selected[key] = v, row
    assert sum(row is not None for row, _ in controls.values()) == 210 and selected
    return selected


def bare(frame):
    return {
        k: bytes(w % 8 for w in bytes.fromhex(raw)).hex() for k, raw in frame.items()
    }


def confirm_pages(frame, sites, chart, initial, saved):
    """Reconstruct first-copy pages from the locally ordered, matched tickets."""
    words = {int(k): bytes.fromhex(s) for k, s in frame.items()}
    ancestors, receipts, outgoing = WORK["ledger"](bare(frame), sites, chart)
    labels = initial.copy()
    pages = {}
    credits = Counter()
    packets = {}
    for event in ancestors:
        u, local_tick = event
        ink = words[u][local_tick - 1] // 8
        if event in outgoing:
            assert ink == labels[u]
            packets[event] = (ink, pages.get(u))
        else:
            tag, prior = packets.pop(receipts[event])
            assert ink == tag
            credits[u] += 1
            mixed = labels[u] | tag
            if labels[u] != mixed == 3:
                assert u not in pages
                pages[u] = [u, credits[u]]
            labels[u] = mixed
            if prior is not None:
                pages.setdefault(u, prior)
    assert not packets and {str(i): value for i, value in pages.items()} == saved
    return ancestors, receipts, outgoing


def check(key, original, row, prior):
    sites, chart = original["sites"], original["chart"]
    v, c, x = [row[k] for k in ("vertex", "side", "x")]
    assert v == prior["worker"] and c == 6 + v
    side = chart[str(sites[c])][0]
    assert sites[x] == side[(side.index(sites[v]) + 1) % 3] and x in (
        12 + 2 * v,
        13 + 2 * v,
    )
    _, axis = map(int, key.split("/"))
    assert set(row["arms"]) == {
        f"{arm}/{control}"
        for arm in ("via", "bypass")
        for control in ("both", "one_label", "no_extra")
    }
    merged = {}
    for name, run in row["arms"].items():
        arm, control = name.split("/")
        side_input = control != "no_extra"
        prefix, purchase, tail = [run[k] for k in ("prefix", "purchase", "tail")]
        assert bare(prefix) == prior["prefix"]
        stock = [1] * 6 + [0] * 18
        stock[axis] += 1
        stock[axis + 3] += 1
        stock, meetings, _ = PAIR["decode"](bare(prefix), stock, sites, chart)
        assert (
            stock == [int(i < 6) + 2 * (i == v) for i in range(24)]
            and meetings[-1][0] == v
        )
        source_tick = (v, len(bytes.fromhex(prefix.get(str(v), ""))))
        stock[c] += run["budget"]
        assert run["budget"] == 1 + side_input and run["status"] == (
            0 if side_input else 8
        )
        stock, _, sales = PAIR["decode"](bare(purchase), stock, sites, chart)
        assert sales == (
            Counter({(c, v if arm == "via" else x): 1}) if side_input else Counter()
        )
        rich = arm == "via" and side_input
        assert stock[v] - 1 == 2 + rich
        stock, _, _ = PAIR["decode"](bare(tail), stock, sites, chart)
        assert stock == run["final"]
        assert stock[:6] == [1] * 6 and stock[c] == 1 and stock[x] == int(side_input)
        assert all(s in (0, 1) for s in stock)
        others = {i for i in range(6, 24) if i != c and stock[i]}
        assert len(others) == 2 + side_input
        log = WORK["join"](WORK["join"](prefix, purchase), tail)
        initial = [0] * 24
        initial[axis], initial[axis + 3] = 1, 2 if control != "one_label" else 0
        for i in (c, 12 + 2 * v, 13 + 2 * v):
            initial[i] = 4
        ancestors, receipts, outgoing = confirm_pages(
            log, sites, chart, initial, run["pages"]
        )
        direct = [
            e
            for e, issue in receipts.items()
            if issue[0] == v and source_tick in ancestors[issue]
        ]
        assert len(direct) == len({u for u, _ in direct}) == 2 + rich
        assert all(
            e not in ancestors[f] and f not in ancestors[e]
            for e, f in combinations(direct, 2)
        )
        if side_input:
            assert (source_tick in ancestors[x, 1]) == rich and outgoing[
                receipts[x, 1]
            ] == x
            assert receipts[x, 1][0] == c
        if rich and control == "both":
            assert run["pages"][str(x)] == run["pages"][str(v)]
            assert run["pages"][str(x)][0] == v
        else:
            assert str(x) not in run["pages"]
        asks = run["bids"]
        assert len(asks) == (2 if side_input else 3)
        assert all(bid == [8, {}] for bid in asks[:-1]) and asks[-1][0] == 0
        stock[x] += len(asks) - 1
        _, _, paid = PAIR["decode"](bare(asks[-1][1]), stock, sites, chart)
        assert paid == Counter({(x, c): 1})
        exterior = {
            k: val for k, val in bare(log).items() if int(k) >= 6 and int(k) != c
        }
        merged[name] = exterior, others
    for control in ("both", "one_label", "no_extra"):
        assert merged["via/" + control] == merged["bypass/" + control]
    assert merged["via/both"] == merged["via/one_label"]
    return tuple(sorted(merged["via/both"][1])), row["arms"]["via/both"]["pages"][
        str(x)
    ]


def main():
    if not __debug__:
        raise SystemExit("Enable assertions.")
    ref = original()
    planned = eligible(ref)
    frames = load(HERE / "books.json.gz")
    assert frames.keys() == planned.keys()
    writers = Counter()
    for k, frame in frames.items():
        ends, writer = check(k, ref, frame, planned[k][1])
        writers[writer[1]] += 1
        if k == "216/2":
            print(
                "216/2, vertex, watcher, three catches, page:",
                ref["sites"][frame["vertex"]],
                ref["sites"][frame["x"]],
                [ref["sites"][u] for u in ends],
                (ref["sites"][writer[0]], writer[1]),
            )
    print("All eligible meetings:", len(frames), "page credit at writer:", writers)


if __name__ == "__main__":
    main()
