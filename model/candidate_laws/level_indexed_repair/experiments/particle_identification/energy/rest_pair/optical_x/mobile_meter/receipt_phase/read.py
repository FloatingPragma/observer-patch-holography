"""Read paid clock shifts, closed-job prices and equal-budget controls."""

from collections import Counter
from fractions import Fraction
from math import gcd
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
LIFT = run_path(str(HERE / "lift.py"))
P, Y, O, R, K = (LIFT[k] for k in ("P", "Y", "O", "R", "K"))
PERIOD = LIFT["PERIOD"]
load = LIFT["read_books"]


def audit(row):
    """Audit both local entries for every issued ticket, including the pilot turns."""
    books = {}
    for stage in ("setup", "books"):
        sent, heard = Counter(), Counter()
        for key, word in row[stage].items():
            u = int(key)
            doors, payers = row["graph"][key]
            for token in bytes.fromhex(word):
                label, op = divmod(token, 8)
                assert op < 6
                if op < 3:
                    sent[u, doors[op], label] += 1
                else:
                    heard[payers[op - 3], u, label] += 1
        assert sent == heard and all(label == 0 for u, v, label in sent)
        books[stage] = bytes.fromhex(row[stage][str(O)])
    return books


def observed(row):
    word = audit(row)["books"]
    payers = row["graph"][str(O)][1]
    hit, clock = (3 + payers.index(u) for u in (R, K))
    cells = word.split(bytes([clock]))
    assert not cells.pop()
    for cell in cells:
        assert all(op == hit or op < 3 for op in cell)
    return tuple(cell.count(hit) for cell in cells)


def rotation(ref, stream):
    positions = [i for i in range(len(ref)) if ref[i:] + ref[:i] == stream]
    (unique,) = positions
    return unique


def cycle(row, period):
    counts = observed(row)
    a, b = counts[21 : 21 + period], counts[21 + period :]
    assert len(a) == len(b) == period and a == b
    return a


def close_price(row, asked, cost):
    bid = row["bid"]
    assert bid["shot"] == asked and bid["cost"] == cost
    u, v, op, inc, ordinal, credit = bid["ticket"]
    assert u == O and ordinal == 1 and credit > 0
    assert row["graph"][str(u)][0][op] == v
    assert row["graph"][str(v)][1][inc - 3] == u
    assert bytes.fromhex(row["books"][str(O)]).count(op) == 1
    assert bytes.fromhex(row["books"][str(v)]).count(inc) >= 1
    assert observed(row)[-1] == 1 - cost


def primary():
    archived = LIFT["read_books"]("../books")
    for key, suite in load("books").items():
        width, sense = key.split("/")
        assert (
            suite["tickets"] == archived[f"{sense}/{width}"]["cases"]["real"]["tickets"]
        )
        assert suite["tickets"][7][1] == P and suite["tickets"][8][:2] == [P, Y]
        for mode, period in PERIOD.items():
            controls = []
            for buyer in (P, Y):
                cases = suite["rows"][f"{mode}/{buyer}"]
                ref = cycle(cases["parked"], period)
                native = cycle(cases["release"], period)
                assert cases["release"]["books"] == cases["replacement"]["books"]
                step = 8 if buyer == P else (21 if mode == "line" else 141)
                assert rotation(ref, native) == step
                assert rotation(ref, cycle(cases["standardT"], period)) == 1
                assert rotation(ref, cycle(cases["standardR"], period)) == (
                    55 if mode == "line" else 47
                )
                if mode == "line":
                    assert (
                        rotation(ref, cycle(cases["twelve"], period))
                        == 12 * step % period
                    )
                    selected = 22 + (ref.index(1) - 12 * step) % period
                    shifted = 22 + (selected - 22 + 1) % period
                    close_price(cases[f"gate{selected}"], selected, 0)
                    close_price(cases[f"gate{shifted}"], shifted, 1)
                controls.append((ref, native))
            (before, paid_before), (after, paid_after) = controls
            assert paid_before == paid_after
            assert rotation(before, after) == (-13 if mode == "line" else -133) % period
    print(
        "Four original flights, eight before/after comparisons, and 16 priced inquiries verified."
    )


def control_batches():
    for suite in load("batches").values():
        for mode, period in PERIOD.items():
            arm = suite["rows"][mode]
            arrays = {k: cycle(row, period) for k, row in arm.items()}
            assert arrays["three-P"] == arrays["eight-Y"]
            assert arrays["414-P"] == arrays["empty"]
            assert rotation(arrays["three-P"], arrays["three-P-one-Y"]) == (
                21 if mode == "line" else 141
            )
            assert arm["three-P"]["setup"][str(O)] != arm["eight-Y"]["setup"][str(O)]
    # If p=y these relations give p^5=p^414=1. If y=p^3 they give
    # p^21=p^414=1. In either case y=1, independent of all angle branches.
    assert gcd(5, 414) == 1 and gcd(21, 414) == 3
    print(
        "Tied recurring words constrain every multiplicative phase of the paired clocks."
    )


def hidden():
    for suite in load("counts").values():
        scaled = {}
        for mode, period in PERIOD.items():
            rows = suite["rows"][mode]
            for row in rows.values():
                audit(row)
            for key in ("setup", "books"):
                assert rows["nineteen-P"][key][str(O)] == rows["mixture"][key][str(O)]
            stationary = LIFT["counter"](rows["empty"])
            for label, row in rows.items():
                reading = LIFT["counter"](row)
                scaled[mode, label] = sum(
                    a - b
                    for a, b in zip(
                        reading[22 : 22 + period], stationary[22 : 22 + period]
                    )
                )
            assert (
                scaled[mode, "nineteen-P"]
                == scaled[mode, "mixture"]
                == (152 if mode == "line" else 456)
            )
            # Same-cost substitution changes both measured means.
            assert scaled[mode, "substitute"] - scaled[mode, "mixture"] == (
                -13 if mode == "line" else -31
            )
            w = "33363996"
            assert (
                rows["nineteen-P"]["setup"][w] == "03"
                and rows["mixture"]["setup"][w] == "0303"
            )
        for label, expected in (("four-P-seven-Y", (4, 7)), ("seven-P-four-Y", (7, 4))):
            left, branch = (scaled[mode, label] for mode in ("line", "branch"))
            assert (
                Fraction(21 * branch - 55 * left, 64),
                Fraction(3 * left - branch, 8),
            ) == expected
    print(
        "Two exact P/Y inversions; nineteen-P and the equal-cost mixture tie at O, while 33363996 distinguishes them."
    )


if __name__ == "__main__":
    assert __debug__
    primary()
    control_batches()
    hidden()
