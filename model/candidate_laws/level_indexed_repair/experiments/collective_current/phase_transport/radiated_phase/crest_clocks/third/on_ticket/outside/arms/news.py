"""What price floor fits four genuine first deliveries in one train opening?"""

from fractions import Fraction as Q
import json
import lzma
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
OLD = run_path(str(HERE / "conversion.py"))
CLOCK = run_path(str(HERE / "beat_read.py"))
F, R, B, P = 62737, 62742, 62832, 63112
# Sender, entry before writing, bit, issue, receiver, receipt.
LEGS = ((F, 2, 1, 4, R, 2), (R, 3, 2, 4, F, 5),
        (F, 5, 4, 6, B, 6), (B, 6, 8, 7, F, 7))


def panel(row, purchase="zero"):
    return {int(u): (*row["chart"][u], bytes.fromhex(word))
            for u, word in row["books"][purchase].items()}


def stripped(books):
    return {u: (a, b, bytes(t % 8 for t in w)) for u, (a, b, w) in books.items()}


def first(row, bits):
    books = panel(row)
    assert row["authored"] == [[u, bit, j] for u, j, bit, *_ in LEGS if bits & bit]
    for u, j, bit, i, v, k in LEGS:
        near, _, send = books[u]
        _, order, receive = books[v]
        out, inc = near.index(v), 3 + order.index(u)
        assert send[i-1] % 8 == out and receive[k-1] % 8 == inc
        assert sum(t % 8 == out for t in send[:i]) == sum(t % 8 == inc for t in receive[:k])
        assert not any(t // 8 & bit for t in send[:j])
        assert not any(t // 8 & bit for t in receive[:k-1])
        assert send[i-1] // 8 == receive[k-1] // 8
        assert receive[k-1] // 8 & bit == bits & bit


def response(row):
    def debit(site, key):
        return sum(t % 8 < 3 for t in bytes.fromhex(row["books"][key][str(site)]))

    def delta(u, v):
        return debit(v, f"{u}/96") - debit(v, "zero")

    return {(u, v): Q(delta(u, u) + delta(v, v) - delta(u, v) - delta(v, u), 288)
            for u, _, _, _, v, _ in LEGS}


def check():
    rows = json.loads(lzma.decompress((HERE / "news.json.xz").read_bytes()))
    assert set(rows) == {f"{rev}/{bits}" for rev in (0, 1) for bits in range(16)}
    meter = OLD["M"]
    previous = meter["load"](OLD["LAB"]["FIRST"].parent / "contacts.json.gz")
    difference, (a, b) = meter["anchors"]()
    assert difference == 4 and 0 < a <= b
    for rev in (0, 1):
        group = [rows[f"{rev}/{bits}"] for bits in range(16)]
        original = previous[f"{rev}/2/blank/period"]
        for bits, row in enumerate(group):
            first(row, bits)
            assert stripped(panel(row)) == panel(group[0])
            for _, _, bit, _, v, k in LEGS:
                if bits & bit:
                    continue
                off, on = [panel(group[s])[v][2] for s in (bits, bits | bit)]
                assert off[:k-1] == on[:k-1] and off[k-1] ^ on[k-1] == bit * 8
        active = group[15]
        for key in ("zero", f"{F}/96", f"{R}/96", f"{B}/96"):
            clean = stripped(panel(active, key))
            for u, (near, order, word) in clean.items():
                assert [near, order] == original["chart"][str(u)]
                assert word.hex() == original["books"][key][str(u)]
        timed = stripped(panel(active))
        clocks = CLOCK["Receiver"](timed)
        assert R in clocks.replies(F, 1) and B in clocks.replies(F, 2)
        assert clocks.issue[F, 1][R] == 1 and clocks.issue[F, 3][R] == 2
        ds = response(active)
        lower = OLD["opening"](timed, ds)
        upper = sum(meter["root"](price)[1] for price in ds.values())
        assert Q(200785, 100000) < lower * difference / b
        assert upper * difference / a < Q(200786, 100000)
        assert Q(61157, 100000) < 2 / upper <= 2 / lower < Q(61158, 100000)
        assert OLD["HIGH"] * upper < 2
    print("64 single-bit contrasts. The exact optical floor requires T/G above 2.00785.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
