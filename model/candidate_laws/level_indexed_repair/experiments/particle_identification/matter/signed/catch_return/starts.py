"""Identify the launch using books on two unmarked optical guides."""

from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
CATCH = HERE.parents[2] / "photon/charged_target/converted_pair"
reader = run_path(str(CATCH / "catch_origin_read.py"))
load, bilateral, walk = (reader[k] for k in ("load", "bilateral", "paid_walk"))
rows = load(CATCH / "catch_origin.json.gz")["rows"]
decode = reader["OPEN"]["J"]["COLD"]["BASE"]["BASE"]["decode_prefix"]


def guide(sense):
    row = rows[f"{sense}/flight"]
    route = decode(row["science"], 1940)
    assert row["origin"] == [1940]
    assert route[-7:] == [32676965, 32676874, 32676891, 32676884, 32676891, 32676894, 32676889]
    upstream, end = route[:-6], route[-6:]
    assert len(upstream) == len(set(upstream)) == {-1: 5164, 1: 5162}[sense]
    assert set(upstream).isdisjoint(end)
    challenge = walk(row["suffix"], route[-1])
    assert len(challenge) == 11 and challenge[-1] == 32676879
    assert set(upstream).isdisjoint(challenge)
    assert {str(u): w for u, w in bilateral(challenge).items()} == row["suffix"]
    assert row["capture"].keys() == row["final"].keys() and len(row["capture"]) == 11
    assert set(upstream).isdisjoint(map(int, row["capture"]))
    words = bilateral(route)
    for u, w in row["capture"].items():
        assert w == words.get(int(u), "")
        assert row["final"][u] == w + row["suffix"].get(u, "")
    short = rows[f"{sense}/fork"]
    assert short["science"] == row["science"][-24:]
    for key in ("capture", "suffix", "final"):
        assert row[key] == short[key]
    return route, row


def common_readers():
    long = guide(-1)[0][:-6]
    short = guide(1)[0][:-6]
    assert long[:5] == [1940, 2035, 2044, 2047, 2042]
    assert short[:3] == [1940, 2035, 2038]
    assert long[5:] == short[3:] and long[5] == 2037
    assert 2038 not in long
    assert rows["-1/flight"]["science"][20:] == rows["1/flight"]["science"][12:]
    for key in ("capture", "suffix", "final"):
        assert rows["-1/flight"][key] == rows["1/flight"][key]
    assert len(set(long) | set(short)) == 5165
    panels = long[1::2]
    assert panels[:3] == [2035, 2047, 2037]
    assert short[1::2] == panels[:1] + panels[2:]
    payer = {}
    for route in (long, short):
        for v, u in zip(route[::2], route[1::2], strict=True):
            slot = reader["OPEN"]["SLOT"](v, u)
            known = payer.setdefault((u, slot), v)
            assert known == v
    return panels, payer


def locate_unknown(instrument, books):
    """Find the first reporting station, allowing one missing branch."""
    panels, payer = instrument
    lo, hi, answer, count = 0, len(panels), None, 0
    while lo < hi:
        mid = (lo + hi) // 2
        # The short route skips 2047. Check 2035 before interpreting
        # silence at 2047. The search reaches 2037 before either one.
        if mid == 1 and lo == 0:
            mid = 0
        u = panels[mid]
        w = bytes.fromhex(books.get(u, ""))
        count += 1
        if not w:
            lo = mid + 1
        elif len(w) == 1:
            assert w[0] < 3
            return u, count
        else:
            assert len(w) == 2 and 3 <= w[0] <= 5 and w[1] < 3
            answer = payer[u, w[0]]
            hi = mid
    assert answer is not None
    return answer, count


def locate(menu, books):
    left, right, count = 0, len(menu) - 1, 0
    while left < right:
        middle = (left + right) // 2
        w = bytes.fromhex(books.get(menu[middle], ""))
        count += 1
        if not w:
            left = middle + 1
        elif len(w) == 1 and w[0] < 3:
            return menu[middle], count
        else:
            assert len(w) == 2 and 3 <= w[0] <= 5 and w[1] < 3
            right = middle - 1
    assert left == right
    return menu[left], count


def verify(sense):
    path, _ = guide(sense)
    instrument = common_readers()
    sites = path[:-6]
    n = len(sites)
    actual = bilateral(path)
    assert locate(sites, actual)[0] == sites[0]
    # Build the predicted books in reverse order by adding one earlier payment.
    books = bilateral(path[-7:])
    assert locate(sites, books)[0] == sites[-1]
    largest = blind = 0
    for i in reversed(range(n)):
        u = sites[i]
        if i < n - 1:
            v = sites[i + 1]
            edge = bilateral([u, v])
            assert u not in books and len(books[v]) == 2
            books[u] = edge[u]
            books[v] = edge[v] + books[v]
            assert books[v] == actual[v]
        assert books[u] == actual[u][-2:]
        start, reads = locate(sites, books)
        assert start == u
        largest = max(largest, reads)
        guess, used = locate_unknown(instrument, books)
        assert guess == u
        blind = max(blind, used)
        # Odd-indexed stations see every adjacent transition. A start at
        # an even index leaves the next odd witness with both entries.
        witness = i | 1
        assert witness < n and len(books[sites[witness]]) == (2 if i % 2 else 4)
        if witness > 1:
            assert sites[witness - 2] not in books
    assert books == actual and largest == blind == 12
    assert 2 ** largest - 1 < n <= 2 ** (largest + 1) - 1
    print(f"{n} possible launches. Fixed readers {n // 2}, adaptive worst case {largest}.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    for sign in (-1, 1):
        verify(sign)
    print("Both routes together. Fixed readers 2582, adaptive worst case 12.")
