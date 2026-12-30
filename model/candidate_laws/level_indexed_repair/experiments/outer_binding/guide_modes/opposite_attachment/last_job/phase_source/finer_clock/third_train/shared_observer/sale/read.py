"""Reprice the mark from signed sales, door surveys and dated receipts."""

import gzip
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent


def unpack(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def verify():
    data = unpack(HERE / "books.json.gz") | unpack(HERE / "four.json.gz")
    prior = unpack(HERE.parent / "later.json.gz")
    extra = unpack(HERE.parent / "same_funding.json.gz")
    prior["runs"]["gravity"].update(extra["runs"]["gravity"])
    assert set(data) == {
        f"{lab}/{arm}" for lab, arms in prior["runs"].items() for arm in arms
    }
    identical = []
    for lab, arms in prior["runs"].items():
        purchases = {}
        for arm, history in arms.items():
            marked = int(arm) != 0
            row = data[f"{lab}/{arm}"]
            assert all(
                history["books"][u].startswith(tape)
                for u, tape in row["prefix"].items()
            )
            assert row["prefix"]["33"] == ("0304" if marked else "03")
            assert (
                33 in prior["openings"][lab]["stock"]
                and 33 not in prior["openings"][lab]["extra"]
            )
            assert "33" not in history["grants"]
            doors, inlets = prior["chart"]["33"]
            assert (inlets[0], inlets[1]) == (16, 52)
            first = prior["openings"][lab]["hands"].get("33", 0)
            slots = [(first + i) % 3 for i in range(3)]
            peers = [doors[s] for s in slots]
            assert peers == [54, 52, 16]
            expected_books = {"33": bytes(slots).hex()}
            for peer in peers:
                receipt = 3 + prior["chart"][str(peer)][1].index(33)
                expected_books[str(peer)] = bytes([receipt]).hex()
            names = (
                [(0, False), (1, False), (2, False)]
                if marked
                else [(0, False), (0, True)]
            )
            assert [(b["withdrawn"], b["replacement"]) for b in row["offers"]] == names
            for sale in row["offers"]:
                removed, fresh = sale["withdrawn"], sale["replacement"]
                available = 1 + marked + fresh - removed
                assert sale["attempts"] == [0] * available + [8] * (3 - available)
                assert sale["funds"] == ([0] if fresh else []) + list(
                    range(available, 3)
                )
                assert sale["books"] == expected_books
                purchases[marked, removed, fresh] = available, sale["books"]
            if arm == "4":
                identical.append(row["offers"])
        assert purchases[False, 0, True] == purchases[True, 0, False]
        assert purchases[False, 0, False] == purchases[True, 1, False]
        print(lab, "marked / dark unfunded jobs: 2 / 1; fresh basket price: 1 / 2")
    assert len(identical) == 3 and identical[0] == identical[1] == identical[2]


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    verify()
