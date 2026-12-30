"""Reconstruct W's reading from ordered receipts and audit the other books."""

from collections import Counter
import gzip
from itertools import product
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
M, W, K = 32674307, 32674310, 32674309


def decode(chart, books):
    return {
        int(home): [
            ("in" if word >= 3 else "out", chart[home][word // 3][word % 3])
            for word in bytes.fromhex(raw)
        ]
        for home, raw in books.items()
    }


def local_count(words):
    dates = [i for i, entry in enumerate(words) if entry == ("in", K)]
    assert len(dates) == 2
    a, b = dates
    return words[a + 1 : b].count(("in", M))


def receipt_date(words):
    """Count K marks preceding each M receipt in W's book."""
    marks = 0
    dates = []
    for entry in words:
        if entry == ("in", K):
            marks += 1
        if entry == ("in", M):
            dates.append(marks)
    assert len(dates) <= 1
    return sum(dates)


def audit(chart, books):
    words = decode(chart, books)
    sent = Counter(
        (home, peer) for home, book in words.items() for op, peer in book if op == "out"
    )
    received = Counter(
        (peer, home) for home, book in words.items() for op, peer in book if op == "in"
    )
    assert sent == received
    clock = words[K]
    assert len(clock) == 6 and all(op == "out" for op, _ in clock)
    assert clock[:3] == clock[3:] and len(set(clock[:3])) == 3
    return words[W], sent


def receiver_dictionary(panel, origin):
    """Use W's three complete words alone to identify the eight prepared cases."""
    options = ("1/AB", "1/BA", "0/AB", "0/BA")
    names = product(("blank", "A", "B", "AB"), (0, 1))
    words = {}
    for arm, bias in names:
        signature = []
        for setting in options:
            books = panel["trials"][f"{origin}/{arm}/{bias}/{setting}"]["books"]
            word = decode(panel["chart"], {str(W): books[str(W)]})[W]
            signature.append(tuple(word))
        words[arm, bias] = signature
    dictionary = {tuple(observation[:3]): case for case, observation in words.items()}
    assert len(dictionary) == 8
    assert len({tuple(observation[:2]) for observation in words.values()}) == 7
    # For each first purchase there is a possible W word for which none
    # of the four second purchases distinguishes every surviving case.
    for first in range(4):
        groups = {obs[first] for obs in words.values()}
        ambiguous = []
        for response in groups:
            group = [obs for obs in words.values() if obs[first] == response]
            if all(len({obs[i] for obs in group}) < len(group) for i in range(4)):
                ambiguous.append(response)
        assert ambiguous
    return dictionary


def main():
    assert __debug__
    data = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
    parent = json.loads(gzip.decompress((HERE.parent / "reset.json.gz").read_bytes()))
    assert set(data) == {
        f"{p}/{cut}" for p in (0, 1) for cut in ("normal", "left", "right")
    }
    settings = 0
    reference = receiver_dictionary(data["0/normal"], "flight")
    for key, panel in data.items():
        p, cut = key.split("/")
        chart, trials = panel["chart"], panel["trials"]
        assert len(trials) == 64
        for origin in ("flight", "local"):
            if cut == "normal":
                assert receiver_dictionary(panel, origin) == reference
            for arm in ("blank", "A", "B", "AB"):
                name = f"{origin}/{arm}"
                inlet = parent[int(p)]["tests"][origin]["" if arm == "blank" else arm][
                    "capture"
                ]
                assert inlet == panel["captures"][name]
                for resident in (0, 1):
                    for diagnostic in (0, 1):
                        prefix = f"{name}/{resident}/{diagnostic}/"
                        forward, reverse = (
                            trials[prefix + order] for order in ("AB", "BA")
                        )
                        fw, outgoing = audit(chart, forward["books"])
                        rw, reversed_outgoing = audit(chart, reverse["books"])
                        a, b = local_count(fw), local_count(rw)
                        assert outgoing == reversed_outgoing
                        assert [v for v in fw if v != ("in", K)] == [
                            v for v in rw if v != ("in", K)
                        ]
                        assert forward["final"] == reverse["final"]
                        active = (
                            cut != "left" and "A" in arm,
                            cut != "right" and "B" in arm,
                        )
                        expected = tuple(
                            (present ^ bool(resident)) * diagnostic
                            for present in active
                        )
                        assert (a, b) == expected, (key, prefix, (a, b), expected)
                        blank = trials[f"{origin}/blank/{resident}/{diagnostic}/AB"][
                            "books"
                        ]
                        offset = local_count(decode(chart, blank)[W])
                        if diagnostic:
                            assert (a ^ offset, b ^ offset) == active
                        shift = receipt_date(rw) - receipt_date(fw)
                        scale = 1 if diagnostic else 2 * resident
                        assert shift == scale * (active[0] - active[1])
                        for order in ("AB", "BA"):
                            assert (
                                trials[prefix + order]
                                == trials[
                                    f"local/{arm}/{resident}/{diagnostic}/{order}"
                                ]
                            )
                        settings += 1
        for order in ("AB", "BA"):
            empty = trials[f"flight/blank/1/1/{order}"]["books"][str(W)]
            pair = trials[f"flight/AB/0/1/{order}"]["books"][str(W)]
            if cut == "normal":
                assert empty == pair
    print("W's intermark counts on the ordinary vacant buyer")
    for arm in ("blank", "A", "B", "AB"):
        panel = data["0/normal"]
        pair = [
            local_count(
                decode(
                    panel["chart"],
                    panel["trials"][f"flight/{arm}/0/1/{order}"]["books"],
                )[W]
            )
            for order in ("AB", "BA")
        ]
        print(f"  {arm:5} {pair[0]} versus {pair[1]}, difference {pair[0]-pair[1]:+d}")
    print(
        f"{settings} paired protocols per collar including biased buyer, dummy purchase, altered guides and fresh deposits."
    )
    print(
        "Three W books distinguish all eight ordinary-guide preparations and buyer settings."
    )


if __name__ == "__main__":
    main()
