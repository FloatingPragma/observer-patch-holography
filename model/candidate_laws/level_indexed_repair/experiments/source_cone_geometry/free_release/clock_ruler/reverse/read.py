"""Test the three calibrated receipt clocks on every source-silent reverse echo."""

from collections import Counter
from fractions import Fraction as F
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
SHARED = run_path(str(HERE.parent / "transfer.py"))
CLOCKS = run_path(str(HERE.parent / "chart.py"))["clocks"]
PREFIX = SHARED["PREFIX"]
LOAD = SHARED["LOAD"]
NAMES = {788046: "H", 788043: "T", 788045: "X"}


def receipt_order(rows, roster, edge):
    """Strict predecessors in the order of all local entries and bilateral tickets."""
    _, _, nodes, parents, _ = PREFIX["R"]["clock_order"](rows, roster, edge)
    site, _, _ = PREFIX["streams"](rows, roster, edge)
    past, anchors = {}, {}
    ticks = Counter()
    for node in nodes:
        ancestors = set()
        for previous in parents[node]:
            ancestors.update(past[previous])
            if previous in anchors:
                ancestors.add(anchors[previous])
        past[node] = ancestors
        home, _, received, _ = site[node]
        label = NAMES.get(home % 1000000)
        if received and label:
            ticks[label] += 1
            anchors[node] = (label, ticks[label])
    return {(a, b) for node, b in anchors.items() for a in past[node]}


def dates_fit(pairs, arm):
    clock = CLOCKS(arm)

    def date(event):
        who, i = event
        q, o = clock[who]
        return o + q * i

    return all(date(a) < date(b) for a, b in pairs)


def accepted_prefix(rows, start_bids, sources):
    kept = []
    for row in rows:
        if not row["returned"] or row["bids"] != start_bids:
            break
        if any(row["words"].get(str(j)) for j in sources):
            break
        kept.append(row)
    return kept


def check(panel, ref):
    counts = Counter()
    h1, h2, t1, t2 = ("H", 1), ("H", 2), ("T", 1), ("T", 2)
    assert panel["sources"] == ref["sources"] and panel["pairs"] == ref["pairs"]
    roster = panel["roster"]
    for home in roster.keys() & ref["roster"].keys():
        assert roster[home] == ref["roster"][home]
    for arm, trial in panel["trials"].items():
        original = ref["trials"][arm]
        assert original["formation"] == trial["formation"]
        assert original["opening_bids"] == trial["opening_bids"]
        forward = original["continuation"]
        rows = forward["rounds"]["on_reply"][:1]
        assert accepted_prefix(rows, trial["opening_bids"], panel["sources"]) == rows
        old = receipt_order(rows, ref["roster"], tuple(forward["edge"]))
        # T receives twice before returning its reply. On C3 this reaches H2,
        # on both controls it reaches H1 before H2.
        assert (t1, t2) in old and (t2, h2) in old
        assert ((t2, h1) in old) == (arm != "C3")
        assert dates_fit(old, arm)
        for name, run in trial["continuation"].items():
            edge = tuple(run["edge"])
            caller, budget = map(int, name.split("-"))
            assert tuple(h % 1000000 for h in edge) == (caller, 788046)
            assert run["opening_clocks"] == [
                [int(caller == 788045 and arm == "C3")] * 2,
                [0, 0],
            ]
            rows = run["rounds"]["on_reply"]
            assert len(rows) == (1 if not rows[0]["returned"] else 2)
            kept = accepted_prefix(rows, trial["opening_bids"], panel["sources"])
            n = len(kept)
            expected = (
                (2 if arm == "C3" else 1)
                if caller == 788043
                else int(arm != "C3" and budget == 8)
            )
            assert n == expected
            counts["programmes"] += 1
            counts["replies"] += sum(r["returned"] for r in rows)
            counts["silent programmes"] += bool(n)
            counts["silent replies"] += n
            if not kept:
                continue
            for stop in range(1, n + 1):
                new = receipt_order(kept[:stop], roster, edge)
                assert not dates_fit(new, arm)
                assert (h2, t1) in new
            if caller == 788043:
                assert (h1, h2) in new
                # Even with coincident issue/arrival endpoints: T1<T2 <= H2 forward
                # but H2 <= T1 in reverse. Strict consecutive T receipts suffice.
                first = kept[:1]
                tickets = SHARED["RADAR"]["echo_tickets"](first, roster, edge)
                (reply,) = (t for t in tickets if t[1:3] == edge[::-1])
                local, matched, _ = PREFIX["streams"](first, roster, edge)
                assert local[matched[reply]["send"][0]][3] == 2
                assert local[matched[reply]["receive"][0]][3] == 1
                q, o = CLOCKS(arm)["T"]
                margin = 2 + F(1, 8) - (o + q)
                assert margin == (F(21, 16) if arm == "C3" else F(83, 32))
            print(arm, name, n, "quiet replies; H2 precedes T1")
    assert counts == {
        "programmes": 12,
        "replies": 22,
        "silent programmes": 8,
        "silent replies": 10,
    }
    return counts


def main():
    data = LOAD(HERE / "books.json.gz")
    original = LOAD(
        SHARED["RADAR"]["PREFIX_FILE"].parents[1] / "same_source/books.json.gz"
    )
    assert set(data) == set(original) == {"14", "18"} and data["14"] == data["18"]
    for width in data:
        print("Width", width, dict(check(data[width], original[width])))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
