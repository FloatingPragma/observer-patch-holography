"""Compare the very same named receiver and bonds across archived Level 202 runs."""

from collections import Counter
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
THREE = run_path(str(HERE.parent / "read.py"))
BRIDGE = (
    HERE.parents[3]
    / "experiments/particle_identification/energy/rest_pair/electric_bridge"
)
SIGNED = run_path(str(BRIDGE / "read.py"))
load, paid = SIGNED["load"], SIGNED["paid"]
B, INNER, D, N, X, T, K = (SIGNED[k] for k in ("B", "INNER", "D", "N", "X", "T", "K"))


def main():
    if not __debug__:
        raise SystemExit("Enable assertions.")
    arms = load(HERE.parent / "books.json.gz")
    exchange = load(BRIDGE / "books.json.gz")
    sales = load(BRIDGE / "redemption.json.gz")
    physical = load(BRIDGE / "driven_pickup/books.json.gz")
    cycles = load(BRIDGE / "driven_pickup/neighbours.json.gz")
    TRI = THREE["READ"]
    q, _ = TRI["calibrate"](load(THREE["CHARGE"] / "books.json.gz"))
    assert arms["arms"][0][-3:] == [B, INNER, D]
    assert [q.get(u, 0) for u in (B, INNER, D, N)] == [2, 0, 2, 0]
    assert [q.get(p[1], 0) for p in arms["arms"]] == [0, 0, 0]
    assert arms["stops"] == [X, K, 32676880] and [
        q.get(u, 0) for u in arms["stops"]
    ] == [2, 0, 1]
    expected = Counter((u, v) for p in arms["arms"] for u, v in zip(p, p[1:]))
    # The three original donors pay the first junction and the last junction
    # pays one relay per catcher. This is the full unmarked joint transfer set.
    expected.update((p[1], p[0]) for p in arms["arms"])
    matches = {}
    for arm_priority, panel in arms["archive"].items():
        charts = {int(u): c for u, c in panel["roster"].items()}
        exits = charts[D][0]
        assert exits == [INNER, T, 32674313]
        flow_expected = expected.copy()
        flow_expected.update((D, u) for u in exits)
        flow_expected.update(zip(exits, arms["stops"], strict=True))
        joint = panel["shots"]["0/joint"]
        (stage,) = joint["stages"]
        assert (
            paid(stage["books"], charts) == flow_expected
            and sum(flow_expected.values()) == 57
        )
        for u in arms["stops"]:
            assert panel["shots"]["0/blank"]["bids"][str(u)][:2] == [None, None]
            assert panel["shots"]["0/blank"]["bids"][str(u)][2][0] == u
            misses, hit, paid_again = joint["bids"][str(u)]
            assert misses is None and hit == paid_again and hit[0] == u
            assert charts[u][0][hit[2]] == hit[1] and charts[hit[1]][1][hit[3] - 3] == u
        three_word = stage["books"][str(X)]
        three_sale = joint["bids"][str(X)][1][:4]
        assert len(three_word) == 2 and three_sale[:3] == [X, INNER, 0]
        matched_panels = []
        for key, row in exchange.items():
            if any(row["charts"][str(u)] != charts[u] for u in (B, INNER, D, X)):
                continue
            gain = {int(u): c for u, c in row["charts"].items()}
            inbound = row["guide"]["flight"]["inbound"]
            assert paid(inbound, gain) == {(D, INNER): 1, (INNER, B): 1}
            booking = row["exchange"]["flight"]
            assert booking["capture"] == inbound and booking["fresh_at_B"] == 6
            assert (
                paid(booking["book"], gain)[INNER, X] == 1
                and booking["book"][str(X)] == three_word
            )
            assert three_word == bytes([3 + charts[X][1].index(INNER)]).hex()
            redeemed = sales[key]
            for kind, price in (("present", 1), ("parked", 2)):
                (bid,) = [
                    bid for bid in redeemed["arms"][kind] if bid[2]["ticket"][0] == X
                ]
                page, _, bill = bid
                assert bill["ticket"] == three_sale and page == 1
                assert SIGNED["bid"](
                    bill, {int(u): c for u, c in redeemed["charts"].items()}
                ) == (X, INNER, price, 0)
            matched_panels.append(key)
        assert len(matched_panels) == 2
        matches[arm_priority] = (three_word, three_sale, matched_panels)
    assert matches == {
        "0": ("03", [X, INNER, 0, 5], ["1/0", "1/1"]),
        "1": ("05", [X, INNER, 0, 3], ["0/0", "0/1"]),
    }
    assert set(cycles) == set(physical) and len(cycles) == 8
    totals = set()
    for key, panel in cycles.items():
        charts = {int(u): c for u, c in physical[key]["charts"].items()}
        total = Counter()
        for trial in panel["trials"]:
            row = trial["caught"]
            # Only the five internal jobs were priced. X signed exterior science.
            assert set(map(int, row["after"])) == {B, INNER, D, N, SIGNED["J"]}
            assert str(X) not in row["after"]
            edges = paid(row["paid"], charts)
            for u in (X, K):
                if str(u) in row["paid"]:
                    source = INNER if u == X else N
                    assert (
                        edges[source, u] == 1
                        and row["paid"][str(u)]
                        == bytes([3 + charts[u][1].index(source)]).hex()
                    )
                    total[source, u] += 1
        assert len(panel["trials"]) == 47 and total == {(INNER, X): 9, (N, K): 8}
        totals.add(tuple(sorted(total.items())))
    assert len(totals) == 1
    print("B→I→D on the three-arm guide; D→I→B in the weighed flight.")
    print(
        "Same chart, X's incoming byte, actual funded sale and matched exchange panels:",
        matches,
    )
    print("Residues at the three priced endpoints: 2, 0, 1. Source residues: 0, 0, 0.")
    print(
        "The 47-phase cycle has nine I→X receipts, eight N→K receipts, and no X sale survey."
    )


if __name__ == "__main__":
    main()
