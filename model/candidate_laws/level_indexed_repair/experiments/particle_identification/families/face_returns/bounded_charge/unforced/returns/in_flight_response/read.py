"""Score native contact words and price the moving-minus-parked excess."""

from collections import Counter, defaultdict
import gzip
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
U, V, P, B = 3046, 2875, 3225, 2388


def main():
    with gzip.open(HERE / "books.json.gz", "rt") as f:
        data = json.load(f)
    chart = {int(k): row for k, row in data["sites"].items()}
    ids = {row[0]: key for key, row in chart.items()}

    def check_ticket(ticket):
        payer, payee, w, r, issue, receipt = ticket
        s, t = ids[payer], ids[payee]
        assert issue > 0 and receipt > 0 and w // 8 == r // 8 == 31
        assert w % 8 < 3 and 3 <= r % 8 < 6
        assert chart[s][1][w % 8] == t and chart[t][2][r % 8 - 3] == s
        return s, t

    def free_words(book):
        paid, received, arrivals = Counter(), Counter(), {}
        for k, (_, credit, encoded) in book.items():
            site = int(k)
            for word in bytes.fromhex(encoded):
                slot = word % 8
                assert word // 8 == 31 and slot < 6
                if slot < 3:
                    paid[site, chart[site][1][slot]] += 1
                else:
                    credit += 1
                    source = chart[site][2][slot - 3]
                    received[source, site] += 1
                    arrivals[source, site] = credit
        assert paid == received
        return paid, arrivals

    gate = data["gate"]
    assert check_ticket(gate) == (P, U) and gate[4:] == [763, 808]
    assert set(data["runs"]) == {
        f"{sign}/{steer}" for sign in (-1, 0, 1) for steer in (0, 1)
    }
    for tag, run in sorted(data["runs"].items()):
        sign, steer = map(int, tag.split("/"))
        expected = P if steer else V
        stock = defaultdict(lambda: 1)
        stock[P] = stock[V] = 0
        total = 0
        for stage, net in zip(run["stages"], (sign, 0), strict=True):
            for k, n in stage["grants"].items():
                stock[int(k)] += n
                total += n
            flow = Counter()
            for ticket in stage["tickets"]:
                s, t = check_ticket(ticket)
                assert stock[s] >= 2  # Each preparatory bid works on the parked bank.
                stock[s] -= 1
                stock[t] += 1
                flow[s, t] += 1
            assert flow[U, V] - flow[V, U] == net
            assert [stock[h] for h in (U, V, P)] == [1, 1, 1]
        assert total == 10
        park, keep = (run["branches"][k] for k in ("parked", "retained"))
        assert park["offers"] == [None] * 3
        release, *bids = keep["offers"]
        assert check_ticket(release) == (U, expected)
        assert release[4:] == ([816, 762] if steer else [814, 847])
        winners = [check_ticket(ticket) for ticket in bids if ticket is not None]
        assert winners == ([(P, 3406)] if steer else [(V, 2708)])
        cold, _ = free_words(park["free"])
        hot, dates = free_words(keep["free"])
        assert hot == cold + Counter({(U, expected): 1})
        # All local words of the half agree except the extra debit and receipt.
        for site in set(park["free"]) | set(keep["free"]):
            p = park["free"].get(site)
            h = keep["free"].get(site)
            if p and h:
                assert p[:2] == h[:2]
            old = bytes.fromhex(p[2]) if p else b""
            new = bytes.fromhex(h[2]) if h else b""
            if int(site) == U:
                assert new == old + bytes([release[2]])
            elif int(site) == expected:
                assert new == old + bytes([release[3]])
            else:
                assert old == new
        date = dates[U, expected]
        if steer:
            assert date == 762
        else:
            assert date == (847 if sign == 1 else 848)
            assert keep["free"][str(V)][1] == 846
            assert cold[2708, V] == int(sign != 1)
        print(
            f"Current {sign:+}, steering {steer}: 3046 → {expected} at free receipt {date}; "
            f"isolated receipt {release[5]}, paid onward to {winners[0][1]}."
        )

    with gzip.open(HERE / "onward.json.gz", "rt") as f:
        follow = json.load(f)
    assert follow["gate"] == gate
    assert all(data["sites"].get(k, v) == v for k, v in follow["sites"].items())
    chart.update({int(k): v for k, v in follow["sites"].items()})
    assert set(follow["runs"]) == {"-1/0", "0/0", "1/0"}
    for tag, run in sorted(follow["runs"].items()):
        sign = int(tag.split("/")[0])
        assert run["stages"] == data["runs"][tag]["stages"]
        parked, retained = (run["branches"][k] for k in ("parked", "retained"))
        assert (
            set(parked)
            == set(retained)
            == ({"intervene", "normal"} if sign else {"normal"})
        )
        for side, hot_run in retained.items():
            cold_run = parked[side]
            change = (1 if sign > 0 else -2) if side == "intervene" else 0
            assert hot_run["change"] == cold_run["change"] == change
            if side == "normal":
                for kind, branch in (("parked", cold_run), ("retained", hot_run)):
                    assert (
                        branch["halves"][0]
                        == data["runs"][tag]["branches"][kind]["free"]
                    )
            cold, hot = [], []
            for ind in (0, 1):
                cold.append(free_words(cold_run["halves"][ind])[0])
                hot.append(free_words(hot_run["halves"][ind])[0])
            crowded = (sign != 1) != (side == "intervene")
            dest = 2706 if crowded else 2708
            assert cold[0][2708, V] == int(crowded)
            assert hot[0] == cold[0] + Counter({(U, V): 1})
            assert cold[1][V, 2708] == int(crowded)
            assert hot[1] == cold[1] + Counter({(V, dest): 1})
            assert cold[1][V, 2706] == 0
            date = free_words(hot_run["halves"][1])[1][V, dest]
            print(
                f"Onward, current {sign:+}, 2708 budget change {change:+}: "
                f"one extra 2875 → {dest}, received at {date}."
            )


if __name__ == "__main__":
    assert __debug__
    main()
