"""Check the price of an immediate direct payment using the measured dose series."""

from fractions import Fraction
import gzip
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
REGION = HERE.parent
DOORS = (43, 95, 45)
MASKS = {2, 3, 6, 7, 10, 11, 14, 15}


def task_prices(gate):
    trials = gate["taskRuns"]
    assert len(trials) == 4
    prices = {}
    full = trials[-1]
    assert {c["to"] for c in full} == set(DOORS)
    for dose, run in enumerate(trials):
        assert len(run) == min(dose + 1, 3)
        for contact, fully_funded in zip(run, full):
            assert contact == fully_funded
            payee = contact["to"]
            payer, port, number = contact["ticket"]
            assert payer == 66 and port == DOORS.index(payee) and number > 0
            assert contact["issue"] == gate["receipt"] and contact["receipt"] > 0
            prices.setdefault(payee, dose)
    return tuple(prices[h] for h in DOORS)


def summarize():
    data = json.loads(gzip.decompress((HERE / "tasks.json.gz").read_bytes()))
    clocks = json.loads((REGION / "clock_decision/pulse-intervals.json").read_text())
    receiver_orders = json.loads(
        gzip.decompress(
            (REGION / "clock_decision/receipt_order/receipts.json.gz").read_bytes()
        )
    )
    assert set(data) == {"1500", "1501"}
    for opening, arms in data.items():
        assert set(map(int, arms)) == MASKS
        local = receiver_orders[opening]
        key = ",".join(map(str, local["registeredOrder"]))
        records = local["orders"][key]
        movement = {}
        for mask, gates in arms.items():
            prices = []
            train = clocks[opening]["arms"][mask]["paidTrain"]
            assert set(gates) == {"8", "9"}
            for rank in (8, 9):
                gate = gates[str(rank)]
                assert gate["batch"] == [45] and gate["receipt"] == train[rank - 1][2]
                prices.append(task_prices(gate))
            raw = records[mask]
            sender_zero, receiver_zero = raw["openingCredits"]
            sender = [
                local["senderPriority"][(w & 7) - 3]
                for w in bytes.fromhex(raw["senderWords"])
                if w & 7 >= 3
            ]
            source = all(sender[t - sender_zero - 1] == 26 for t in (1933, 1935))
            assert source == (opening == "1500" and mask == "11")
            # Count 66's own debits after receipt 8 and before receipt 9.
            first, last = (gates[str(i)]["receipt"] for i in (8, 9))
            date, issues = receiver_zero, []
            for w in bytes.fromhex(raw["receiverWords"]):
                if w & 7 >= 3:
                    date += 1
                elif first <= date < last:
                    issues.append(w & 7)
            assert len(issues) == last - first
            assert issues == [i % 3 for i in range(len(issues))]
            assert prices[1] == tuple((p - len(issues)) % 3 for p in prices[0])
            assert prices[0] == (0, 1, 2)
            assert prices[1] == ((2, 0, 1) if source else (0, 1, 2))
            movement[int(mask)] = sum((a - b) ** 2 for a, b in zip(*prices))
        # The ensemble mean is affine in t. Both endpoints determine the line.
        for t in (-1, 0, 1):
            weights = {
                m: Fraction(1 + t * (-1) ** ((m & 13).bit_count()), 8) for m in MASKS
            }
            assert sum(weights.values()) == 1
            value = sum(weights[m] * movement[m] for m in MASKS)
            assert value == (Fraction(3 * (1 + t), 4) if opening == "1500" else 0)
        print(
            f"Opening {opening}: 64 dose trials verified; switch on {sum(bool(x) for x in movement.values())} of 8 placements."
        )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Verification needs assertions")
    summarize()
