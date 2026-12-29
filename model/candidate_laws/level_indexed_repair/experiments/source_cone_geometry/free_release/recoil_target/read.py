"""Recover the first target's code, its original page, and the allowed unit assignments."""

from collections import Counter
import gzip
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent


def events(cut, home, rosters, earlier=None):
    words = bytes.fromhex(cut["books"][str(home)])
    prefix = bytes.fromhex(earlier["books"][str(home)]) if earlier else b""
    assert words.startswith(prefix)
    result = []
    for w in words[len(prefix) :]:
        op = w & 7
        assert op < 6
        kind = "in" if op >= 3 else "out"
        peer = rosters[str(home)][kind == "in"][op % 3]
        result.append((kind, peer, w >> 3))
    if earlier is not None:
        assert cut["reports"][str(home)]["credit"] - earlier["reports"][str(home)][
            "credit"
        ] == sum(k == "in" for k, _, _ in result)
    return result


def copies(cut, home):
    return cut["reports"][str(home)]["copies"]


def bare(cut):
    return {
        u: bytes(x & 7 for x in bytes.fromhex(book)) for u, book in cut["books"].items()
    }


def account(route, home, switch):
    # Assign distinct trial names to the counted units and spend an actual
    # available surplus on every independently reconstructed ticket.
    holdings = {u: {str(u)} for u in route[:-1]}
    holdings[route[-1]] = set()
    carrier = "incident"
    holdings[route[0]].add(carrier)
    for payer, payee in zip(route, route[1:]):
        assert len(holdings[payer]) == 2 and carrier in holdings[payer]
        if payer == home and switch:
            carrier = str(home)
        holdings[payer].remove(carrier)
        holdings[payee].add(carrier)
    assert all(len(stock) == 1 for stock in holdings.values())
    return next(iter(holdings[home])), next(iter(holdings[route[-1]]))


def main():
    data = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
    totals = Counter()
    assert set(data) == {"3", "4"}
    for width, survey in data.items():
        j, a, b, c, d, f, z = survey["sites"]
        rosters = survey["rosters"]
        rows = survey["rows"]
        for key, row in rows.items():
            sense, at_a, first = map(int, key.split("/"))
            assert sense in (-1, 1) and at_a in (1, 2) and first in (a, b)
            codes = {a: at_a, b: 3 - at_a}
            assert codes[first] in (1, 2)
            prepared, hit = row["before"], row["after"]
            assert row["blank"] == prepared and row["end"]["none"] == hit
            for u, payer in ((a, d), (b, f)):
                assert events(prepared, u, rosters) == [("in", payer, codes[u])]
                assert ("out", u, codes[u]) in events(prepared, payer, rosters)
                assert copies(prepared, u)[codes[u] - 1] == [u, 1]
            for u in (j, c):
                assert events(prepared, u, rosters) == [] and copies(prepared, u) == [
                    None,
                    None,
                ]
            route = [j, a, j, b, j, c] if first == a else [j, b, j, c]
            expected = {u: [] for u in (a, b, c, j)}
            payload = 4
            for u, v in zip(route, route[1:]):
                if u in codes:
                    payload |= 8 | codes[u]
                expected[u].append(("out", v, payload))
                expected[v].append(("in", u, payload))
            assert all(
                events(hit, u, rosters, prepared) == values
                for u, values in expected.items()
            )
            first_word = next(
                w for kind, _, w in events(hit, j, rosters, prepared) if kind == "in"
            )
            assert first_word & 3 == codes[first]
            assert copies(hit, c)[codes[first] - 1] == [first, 1]
            assert copies(hit, j) == copies(hit, c)
            assert copies(hit, c)[codes[a] - 1] == ([a, 1] if first == a else None)
            assert [row["prices"]["before"][str(u)][0] for u in (a, b, c)] == [1, 1, 2]
            assert [row["prices"]["after"][str(u)][0] for u in (a, b, c)] == [1, 1, 1]
            assert hit["reports"][str(c)]["credit"] == 1
            assert hit["reports"][str(j)]["credit"] == (2 if first == a else 1)
            for change in ("target", "catcher", "both"):
                end = row["end"][change]
                for who, receiver, enabled in (
                    (first, d if first == a else f, change in ("target", "both")),
                    (c, z, change in ("catcher", "both")),
                ):
                    if not enabled:
                        continue
                    direct = next(
                        e for e in events(end, who, rosters, hit) if e[0] == "out"
                    )
                    assert direct[1] == receiver and direct[2] & codes[first]
                    heard = next(
                        e for e in events(end, receiver, rosters, hit) if e[0] == "in"
                    )
                    assert heard == ("in", who, direct[2])
                    assert copies(hit, receiver)[codes[first] - 1] is None
                    assert copies(end, receiver)[codes[first] - 1] == [first, 1]
            assert account(route, first, False) == (str(first), "incident")
            assert account(route, first, True) == ("incident", str(first))
            other = rows[f"{sense}/{3 - at_a}/{first}"]
            assert all(
                bare(left) == bare(right)
                for left, right in (
                    (prepared, other["before"]),
                    (hit, other["after"]),
                    *((row["end"][x], other["end"][x]) for x in row["end"]),
                )
            )
            totals["first target code"] += 1
            totals["two paid copies"] += 1
    collar_count = Counter()
    for key, left in data["3"]["rows"].items():
        right = data["4"]["rows"][key]
        assert (
            left["before"] == right["before"]
            and left["after"] == right["after"]
            and left["prices"] == right["prices"]
        )
        for branch, v in left["end"].items():
            if v != right["end"][branch]:
                collar_count[(int(key.split("/")[-1]), branch)] += 1
    assert collar_count == {(b, "both"): 4}
    print(dict(totals), "later complete survey collar differences", dict(collar_count))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
