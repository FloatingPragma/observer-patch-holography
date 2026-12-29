"""Match original flights, paid bids and each successive one-job return from 124."""

from collections import deque
import gzip
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
RANGE = HERE.parents[2] / (
    "source_cone_geometry/free_release/ow26_closure/retained_source/shell_balance/"
    "wake/reporter/prepaid/exterior/stationary/circuit/held/radar/release_range"
)


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def path(book, source, chart):
    """One grant on a settled bank leaves one possible mobile surplus."""
    words = {int(h): deque(bytes.fromhex(raw)) for h, raw in book.items()}
    route = [source]
    while words.get(route[-1]):
        u = route[-1]
        issue = words[u].popleft()
        k = issue % 8
        assert k < 3
        v = chart[str(u)]["doors"][k]
        receipt = words[v].popleft()
        j = receipt % 8
        assert (
            3 <= j < 6
            and chart[str(v)]["incoming"][j - 3] == u
            and issue // 8 == receipt // 8
        )
        route.append(v)
    assert not any(words.values())
    return route


def price(offers, u, chart):
    assert offers and len(offers) <= 3 and all(not b for b in offers[:-1])
    route = path(offers[-1], u, chart)
    assert len(route) == 2
    return len(offers) - 1


def plain(book):
    return {
        h: bytes(x % 8 for x in bytes.fromhex(raw)).hex() for h, raw in book.items()
    }


def main():
    archive = load(HERE / "books.json.gz")
    previous = load(RANGE / "books.json.gz")
    b, c, charts = archive["B"], archive["C"], archive["chart"]
    charge = load(HERE.parents[1] / "charge/books.json.gz")
    assert len(charts) == 86 and len(charge["sites"]) == 85
    assert {int(h) for h in charts}.isdisjoint(charge["sites"])
    rows = archive["rows"]
    assert b == 25 and set(rows) == {"blank", "C3", "C1", "localB", "localC"}
    for arm, marked in archive["marked"].items():
        reference = previous["rows"][f"{arm}/0/20"]
        assert all(
            r["leg"] == o["leg"] for r, o in zip(marked["cuts"], reference, strict=True)
        )
        assert all(
            plain(r["leg"]) == o["leg"]
            for r, o in zip(marked["cuts"], rows[arm]["cuts"], strict=True)
        )
        assert all(
            plain(r["words"]) == o["words"]
            for r, o in zip(marked["shots"], rows[arm]["shots"], strict=True)
        )
    assert set(archive["marked"]) == {"blank", "C3"}

    traces, words_at_buyer = {}, {}
    for arm, row in rows.items():
        depositC = arm in ("C3", "C1", "localC")
        cut_prices = []
        for cut in row["cuts"]:
            bids = {
                int(h): price(offers, int(h), charts)
                for h, offers in cut["bids"].items()
            }
            assert bids[b] == 2 - int(arm == "localB") and bids[c] == 2 - int(depositC)
            cut_prices.append([bids[h] for h in (20, 115, 124)])
        assert cut_prices == [[0, 1, 2], [1, 0, 2], [1, 1, 1]]
        assert row["cuts"][0]["leg"] == {}
        assert path(row["cuts"][1]["leg"], 20, charts) == [20, 115]
        assert path(row["cuts"][2]["leg"], 115, charts) == [115, 124]
        if arm in ("blank", "localB", "localC"):
            assert row["formation"] == {}
        credit = 1
        assert len(row["shots"]) == 35
        traces[arm], words_at_buyer[arm] = [], []
        for step, shot in enumerate(row["shots"], start=1):
            route = path(shot["words"], 124, charts)
            returns = [i for i in range(1, len(route)) if route[i] == 124]
            credit += len(returns)
            assert credit == shot["credit124"]
            traces[arm].append(route)
            words_at_buyer[arm].append(shot["words"].get("124", ""))
            if step in (11, 14, 35):
                before = price(shot["source_before"], c, charts)
                after = price(shot["source_after"], c, charts)
                assert (before, after) == (
                    (2, 1) if arm == "blank" and step == 11 else (1, 1)
                )
            if step == 11 and arm in ("blank", "localC"):
                expected = [2, 1] if arm == "blank" else [1, 0, 1]
                assert [a["paid"] for a in shot["impact"]] == list(
                    range(8, 8 + len(expected))
                )
                for a, x in zip(shot["impact"], expected, strict=True):
                    assert path(a["words"], 124, charts) == route[: a["paid"] + 1]
                    assert (
                        a["credit"] == (a["paid"] >= 9)
                        and price(a["price"], c, charts) == x
                    )

    assert traces["blank"][:10] == traces["localC"][:10]
    closed = traces["blank"][10]
    passed = traces["localC"][10]
    assert (
        len(closed) == 10
        and closed[-1] == c
        and passed[:10] == closed
        and len(passed) == 15
    )
    assert str(passed[-1]).endswith("364114") and all(
        c not in traces[k][10] for k in ("C3", "C1")
    )
    assert all(c not in r for k in ("blank", "localC") for r in traces[k][:10])

    def first(arm):
        return next(
            i
            for i, (x, y) in enumerate(
                zip(words_at_buyer["blank"], words_at_buyer[arm], strict=True), 1
            )
            if x != y
        )

    assert {k: first(k) for k in ("C3", "C1", "localC", "localB")} == {
        "C3": 14,
        "C1": 35,
        "localC": 35,
        "localB": 4,
    }
    for index, expected in (
        (14, {"blank": [], "C1": [], "C3": [12, 18], "localC": [], "localB": [12, 18]}),
        (
            35,
            {
                "blank": [],
                "C1": [4, 6, 8],
                "C3": [20, 36, 38],
                "localC": [4, 6, 8],
                "localB": [4, 6, 8, 70, 86, 88],
            },
        ),
    ):
        for arm, indices in expected.items():
            route = traces[arm][index - 1]
            assert [j for j in range(1, len(route)) if route[j] == 124] == indices
    assert all(r["shots"][12]["credit124"] == 9 for r in rows.values())
    assert (
        rows["blank"]["shots"][33]["credit124"]
        == rows["localC"]["shots"][33]["credit124"]
        == 33
    )
    assert c not in traces["C3"][13] and c not in traces["blank"][13]
    assert traces["localC"][34].index(c) == 23
    print("Original 20 → 115 → 124 work prices agree on both preparations.")
    print(
        "Release 11 at C[1]: same nine transfers, captured or re-emitted for five more."
    )
    print(
        "124 first separates C3 on release 14 and a single deposit at C on release 35."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
