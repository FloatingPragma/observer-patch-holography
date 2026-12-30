"""Reconstruct each single freely funded path and the fixed source-off work ruler."""

from collections import deque
from fractions import Fraction
from pathlib import Path
from runpy import run_path
import gzip
import json

HERE = Path(__file__).resolve().parent
SOURCE = (
    HERE.parent
    / "ow26_closure/retained_source/shell_balance/wake/reporter/prepaid"
    / "exterior/stationary/circuit/held/radar/release_range/radar/source_preserved"
)
ARMS = ("blank", "direct", "C3")


def load(p):
    return json.loads(gzip.decompress(p.read_bytes()))


def flight(h, words, chart, loss=0):
    books = {int(s): deque(bytes.fromhex(t)) for s, t in words.items()}
    path = [h]
    while books.get(h):
        sent = books[h].popleft()
        assert sent % 8 < 3
        v = chart[str(h)]["doors"][sent % 8]
        path.append(v)
        if v is None:
            break
        received = books[v].popleft()
        assert 3 <= received % 8 < 6 and received // 8 == sent // 8
        assert chart[str(v)]["incoming"][received % 8 - 3] == h
        h = v
    assert not any(books.values()) and (path[-1] is None) == bool(loss)
    return path


def bid(h, offers, chart):
    for n, words in enumerate(offers):
        path = flight(h, words, chart)
        assert len(path) == 1 + (n == len(offers) - 1)
    assert 0 < n <= 2
    return n, path[-1]


def first_difference(a, b):
    assert a[0] == b[0]
    for i, (x, y) in enumerate(zip(a, b)):
        if x != y:
            return a[i - 1], x, y
    n = min(len(a), len(b))
    if len(a) != len(b):
        return a[n - 1], a[n] if len(a) > n else None, b[n] if len(b) > n else None
    return None


def compare(r):
    b, c = r["sources"]
    chart = r["roster"]
    arms = r["arms"]
    members = {int(h) for h in arms["C3"]["formation"]}
    launchers = sorted(
        (
            {20, 23}
            | members
            | {v for h in members for v in chart[str(h)]["doors"] if v is not None}
        )
        - {b, c}
    )
    results = []
    buyers = {c}
    for arm in ARMS:
        assert set(map(int, arms[arm]["shots"])) == set(launchers)
        assert bool(arms[arm]["formation"]) == (arm == "C3")
    for h in launchers:
        paths = []
        offers = []
        for arm in ARMS:
            row = arms[arm]
            shot = row["shots"][str(h)]
            start = [
                bid(v, offer, chart)
                for v, offer in zip((b, c), row["bids"], strict=True)
            ]
            assert [v[0] for v in start] == [2, 2 if arm == "blank" else 1]
            assert shot["loss"] == 0
            got = flight(h, shot["words"], chart, shot["loss"])
            offers.append(shot["bid"])
            cost, nxt = bid(h, shot["bid"], chart)
            assert (len(got) > 1) == (cost == 1)
            if cost == 1:
                assert got[1] == nxt
            post = [
                bid(v, offer, chart)[0]
                for v, offer in zip((b, c), shot["bids"], strict=True)
            ]
            for site, old, new in zip((b, c), start, post, strict=True):
                assert new == old[0] - int(got[-1] == site)
            paths.append(got)
        blank, direct, formed = paths
        if c in blank:
            assert (
                blank[-1] == c
                and direct[: len(blank)] == blank
                and len(direct) > len(blank)
            )
            assert direct[len(blank)] == bid(c, arms["direct"]["bids"][1], chart)[1]
        else:
            assert direct == blank
        match = not arms["C3"]["formation"].get(str(h))
        if match:
            assert offers[0] == offers[1] == offers[2]
        source_free = all(b not in p and c not in p for p in (blank, formed))
        first = first_difference(formed, blank)
        for arm_path in (direct, formed):
            difference = first_difference(arm_path, blank)
            if difference:
                buyers.update({h, *(v for v in difference if v is not None)})
        results.append((h, paths, match, source_free, first))
    return results, sorted(buyers)


def observation(box):
    b, c = box["sources"]
    rows, buyers = compare(box)
    work = run_path(str(SOURCE.parents[1] / "read.py"))["calibration"](
        box["survey"], buyers, box["roster"]
    )[96]
    assert len(rows) == 24 and len(buyers) == 20
    assert [sum(len(paths[i]) > 1 for _, paths, *_ in rows) for i in range(3)] == [
        18,
        18,
        20,
    ]
    positive = [(ps[0], ps[1]) for _, ps, *_ in rows if c in ps[0]]
    assert len(positive) == 4
    assert {len(d) - len(v) for v, d in positive} == {5}
    assert sum(match for _, _, match, _, _ in rows) == 13
    assert sum(match and quiet for _, _, match, quiet, _ in rows) == 7
    witnessed = [
        (h, path, diff)
        for h, path, match, quiet, diff in rows
        if match and quiet and diff is not None
    ]
    [(h, (blank, direct, formed), (u, x, y))] = witnessed
    assert blank == direct and blank[:2] == formed[:2] == [h, u]
    assert all(site not in {b, c} for site in blank + formed)
    assert [len(blank) - 1, len(formed) - 1] == [3, 9]
    assert [v % 1_000_000 for v in (h, u, x, y, c)] == [
        788043,
        788058,
        788063,
        788053,
        788037,
    ]
    chart = box["roster"]
    for arm in ARMS:
        words = box["arms"][arm]["shots"][str(h)]["words"]
        entry = bytes.fromhex(words[str(u)])
        # The first receive at u has the same labelled sender in all arms.
        assert entry[0] == 3 and chart[str(u)]["incoming"][0] == h
        assert entry[1] == (9 if arm == "C3" else 0)
        assert chart[str(u)]["doors"][entry[1] % 8] == (x if arm == "C3" else y)
        prior = box["arms"][arm]["formation"]
        assert prior.get(str(u), "") == ("0d08" if arm == "C3" else "")
        source_offers = box["arms"][arm]["shots"][str(h)]["bids"]
        assert [
            bid(site, q, chart)[0]
            for site, q in zip((b, c), source_offers, strict=True)
        ] == [2, 2 if arm == "blank" else 1]
    squared = tuple(work[v, c] for v in (h, u, x, y))
    assert squared == tuple(Fraction(v, 288) for v in (374, 337, 282, 361))
    # Matched first leg, reverse radial response, before contact with either source.
    [(launch, control_paths, prior_match, _, split)] = [r for r in rows if r[0] == 12]
    counter_station, outwards, inwards = split
    assert prior_match and {b, c}.isdisjoint(
        (launch, counter_station, outwards, inwards)
    )
    assert [route[:3] for route in control_paths] == [
        [launch, counter_station, inwards],
        [launch, counter_station, inwards],
        [launch, counter_station, outwards],
    ]
    assert tuple(work[v, c] for v in (counter_station, outwards, inwards)) == tuple(
        Fraction(v, 288) for v in (282, 343, 189)
    )
    return squared


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    boxes = load(HERE / "books.json.gz")
    original = load(SOURCE / "books.json.gz")
    assert set(boxes) == {"14", "18"}
    for width, box in boxes.items():
        for arm in ARMS:
            assert (
                box["arms"][arm]["formation"]
                == original[width]["trials"][arm]["formation"]
            )
        radii = observation(box)
        print(
            f"Width {width}: 4/4 stocked-C continuations; 20/20 noncontacts match. "
            "Of 13 common launchers, 7 avoid both sources; 1 branches."
        )
        print(
            "Squared work ranges (launch, fork, formed successor, control successor):",
            *radii,
        )
    # Stronger than the prospective hold: all enrolled receipt words repeat.
    assert boxes["14"] == boxes["18"]
    print(
        "All signed books, opening/closing bids, station roster and ruler replay across collars."
    )
