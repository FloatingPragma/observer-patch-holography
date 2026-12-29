"""Read the optical origin, two reciprocal tickets, task prices and witness orders."""

from collections import Counter
from itertools import product
from pathlib import Path
from runpy import run_path
import gzip
import json

HERE = Path(__file__).resolve().parent
X, L, R, M = 32676889, 32676876, 32676866, 32670739
OPT = run_path(
    str(HERE.parents[3] / "photon/charged_target/converted_pair/opened_x_read.py")
)
ticket = OPT["ticket"]


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def prices(cut):
    prices = []
    for u in (X, L):
        cost, payer, payee, out, got = cut["prices"][str(u)]
        assert [payer, payee, out, got] == ticket(u, payee)
        assert cost in (0, 1, 2)
        prices.append(cost)
    return tuple(prices)


def markers(row):
    for k, data in row["markers"].items():
        index, source = map(int, k.split("/"))
        receiver, marker = (L, M) if source == X else (X, R)
        observed = [e for e in data["events"] if e[1] == receiver]
        assert all(e == ticket(e[0], e[1]) for e in data["events"])
        assert data["received"] == bytes(e[3] for e in observed).hex()
        expected = (
            [source, marker]
            if row["cuts"][index]["prices"][str(source)][0] == 0
            else [marker, source]
        )
        assert [e[0] for e in observed] == expected


def read_arm(row):
    first = row["before"]
    assert not first["active"]
    current = row["cuts"][0]
    assert (
        current["total_issues"] == first["total_issues"]
        and first["books"] == current["books"]
    )
    after = list(prices(first))
    if row["funded"] is not None:
        after[(X, L).index(row["funded"])] -= 1
    assert tuple(after) == prices(current)
    assert len(row["cuts"]) == len(row["tickets"]) + 1
    for i, cut in enumerate(row["cuts"]):
        assert cut["active"] == [u for u, cost in zip((X, L), prices(cut)) if cost == 0]
        if i == 0:
            continue
        u, v, op, got = row["tickets"][i - 1]
        prior = row["cuts"][i - 1]
        assert [u, v, op, got] == ticket(u, v) and prior["active"] == [u]
        assert cut["total_issues"] == prior["total_issues"] + 1
        for w in (X, L, M, R):
            delta = bytes([op] if w == u else [got] if w == v else [])
            assert cut["books"][str(w)] == prior["books"][str(w)] + delta.hex()
        costs = list(prices(prior))
        costs[(X, L).index(u)] += 1
        costs[(X, L).index(v)] -= 1
        assert tuple(costs) == prices(cut)
    markers(row)


def custody():
    # Distinct bookkeeping labels used only to test what undistinguished grants can explain.
    assignments = Counter()
    for first, second_index in product(("optical", "trigger"), range(2)):
        back = (first, "L resident")[second_index]
        assignments[
            (
                "L" if first == "optical" else "X",
                "X" if first != "optical" or back == "optical" else "L",
            )
        ] += 1
    assert assignments == {("X", "X"): 2, ("L", "X"): 1, ("L", "L"): 1}


def main():
    reported = load(HERE / "books.json.gz")
    old = load(HERE.parent / "books.json.gz")
    assert set(reported) == {"-1", "1"}
    for sense, study in reported.items():
        rows = study["rows"]
        assert study["ref"] == old[sense + "/flight"]["ref"]
        assert set(rows) == {
            "flight",
            "direct",
            "local",
            "vacant",
            "quiet",
            "other",
            "copied",
        }
        for row in rows.values():
            read_arm(row)
        light = rows["flight"]
        assert light["before"]["total_issues"] == study["ref"]["payments"]
        assert light["before"]["books"][str(X)] == study["ref"]["capture"][str(X)]
        assert light["before"]["books"][str(L)] == ""
        pairs = [ticket(X, L), ticket(L, X)]
        for k in ("flight", "direct", "local"):
            row = rows[k]
            assert row["tickets"] == pairs
            assert list(map(prices, row["cuts"])) == [(0, 1), (1, 0), (0, 1)]
            for key in (f"0/{X}", f"0/{L}", f"1/{L}"):
                assert row["markers"][key] == light["markers"][key]
        assert all(not rows[k]["tickets"] for k in ("vacant", "quiet"))
        assert (
            prices(rows["vacant"]["cuts"][0])
            == prices(rows["quiet"]["before"])
            == (1, 1)
        )
        other = rows["other"]
        assert other["tickets"] == pairs[::-1] and list(map(prices, other["cuts"])) == [
            (1, 0),
            (0, 1),
            (1, 0),
        ]
        copy = rows["copied"]
        assert copy["tickets"] == [pairs[1]]
        assert [c["prices"] for c in light["cuts"][1:]] == [
            c["prices"] for c in copy["cuts"]
        ]
        assert light["markers"][f"1/{L}"] == copy["markers"][f"0/{L}"]
        assert light["cuts"][1]["books"][str(L)] != copy["cuts"][0]["books"][str(L)]
        assert light["cuts"][1]["books"][str(X)] != copy["cuts"][0]["books"][str(X)]
    custody()
    print(
        "In both 1940 senses, X and L witness X→L→X; immediately affordable tasks alternate X, L, X."
    )
    print(
        "A paid marker at each listener distinguishes early and helped issues. Direct loading repeats both."
    )
    print(
        "A local L trigger reproduces the second payment and its prices. Three optical-unit itineraries fit."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
