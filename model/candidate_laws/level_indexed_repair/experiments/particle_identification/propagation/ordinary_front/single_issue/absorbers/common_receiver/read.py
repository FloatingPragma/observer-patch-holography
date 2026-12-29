"""Read all transfer endpoints from the earlier independent chart and the archived books."""

from collections import defaultdict
import gzip
from itertools import product
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
ORIGINAL = HERE.parent


def load(p):
    return json.loads(gzip.decompress(p.read_bytes()))


def verify():
    data = load(HERE / "books.json.gz")
    chart = load(ORIGINAL.parent.parent / "books.json.gz")["charts"]
    old = load(ORIGINAL / "books.json.gz")["rows"]
    shots = data["results"]
    u0, u1, j, c = 390, 1640, 170, 237
    assert set(data["paths"][0]) & set(data["paths"][1]) == {158, 155, j, c}
    assert len(shots) == 16
    for arm, opened, funded, bit in product((0, 1), (0, 1), (0, 1), (0, 1)):
        path = data["paths"][arm]
        assert (
            len(set(path)) == len(path) == 26
            and path[:2] == [158, 155]
            and path[-2:] == [j, c]
        )
        assert path[12] == (u0, u1)[arm] and path[-3] == (175, 187)[arm]
        use = (path if opened else path[:-1]) if funded else []
        row = shots[f"{path[2]}/{opened}/{funded}/{bit}"]
        expected = []
        words = defaultdict(bytearray)
        archived = old[f"{path[2]}/0/{funded}/{bit}"]["science"]
        for k, (u, v) in enumerate(zip(use, use[1:]), 1):
            x = 8 * bit + chart[str(u)][0].index(v)
            y = 8 * bit + 3 + chart[str(v)][1].index(u)
            if k <= 12:
                assert [k, bytes([x]).hex()] in archived[str(u)] and [
                    k,
                    bytes([y]).hex(),
                ] in archived[str(v)]
            expected.append([u, v, x, y])
            words[u].append(x)
            words[v].append(y)
        assert expected == row["events"]
        assert row["science"] == {u: words[int(u)].hex() for u in data["priority"]}
        price = 2 - int(bool(funded and opened))
        mark = 8 * bit if price == 1 else 0
        for bid, book in enumerate(row["bids"]):
            assert book == (
                [
                    "237",
                    "238",
                    mark + chart["237"][0].index(238),
                    mark + 3 + chart["238"][1].index(237),
                    1,
                    1,
                ]
                if bid >= price
                else None
            )
        close = 3 + chart["237"][1].index(248)
        assert row["closedBook"] == (words[c] + bytes([close])).hex()
        assert row["closureCredit"] == 1 + int(price == 1)
        assert row["pilot"] == [
            "248",
            "237",
            chart["248"][0].index(237),
            close,
            1,
            row["closureCredit"],
        ]
    one, two = (shots[f"{k}/1/1/1"] for k in (148, 138))
    assert one["science"]["170"] == "0b0a" and two["science"]["170"] == "0d0a"
    assert one["science"]["237"] == two["science"]["237"] == "0c"
    print(
        "Verified both complete routes, all 48 prices and the distinct inlets at 170."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    verify()
