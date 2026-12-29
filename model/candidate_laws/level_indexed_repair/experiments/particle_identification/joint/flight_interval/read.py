"""Find interior consecutive-receipt intervals on the archived single releases."""

from collections import deque
import gzip
import json
from pathlib import Path

PHOTON = Path(__file__).resolve().parents[2] / "photon"


def load(name):
    with gzip.open(PHOTON / name, "rt") as stream:
        return json.load(stream)


def flight(books, sides, incoming, source, closing=None):
    """Rebuild the solo chain from both books, preserving each local word order."""
    rows = {}
    for name, tape in books.items():
        rows[int(name)] = row = deque()
        for word in bytes.fromhex(tape):
            assert word < 6
            row.append(
                ("out", sides[name][word])
                if word < 3
                else ("in", incoming[name][word - 3])
            )
    if closing:
        u, v = closing
        assert rows[u].pop() == ("out", v) and rows[v].pop() == ("in", u)
        assert not rows[u]
    route = [source]
    while rows[route[-1]]:
        u = route[-1]
        kind, v = rows[u].popleft()
        assert kind == "out" and rows[v].popleft() == ("in", u)
        route.append(v)
    assert not any(rows.values())
    return route


def visits(route, site):
    return [i for i, u in enumerate(route) if i and u == site]


def interior_intervals(route):
    """Maximum number of nonoverlapping consecutive-relay receipt intervals.

    Choose the earliest finish compatible with the previous finish. Replacing
    any competing first choice by this one leaves all its later choices feasible.
    """
    last, chain = {}, []
    end = 0
    for i, u in enumerate(route[1:-1], 1):
        if u not in (route[0], route[-1]) and last.get(u, -1) >= end:
            chain.append((u, last[u], i))
            end = i
        last[u] = i
    return chain


def aperture():
    raw = load("angular_aperture/books.json.gz")
    sides = raw["rosters"]
    incoming = {u: sorted(peers) for u, peers in sides.items()}
    lengths = []
    for sector in range(6):
        for orientation in (-1, 1):
            books = raw["books"][f"{sector}/{orientation}/open"]
            route = flight(books, sides, incoming, 1940, (167, 160))
            assert route[-2:] == [417, 160] and not interior_intervals(route)
            # Sector zero recontacts the emitter once after its initial issue.
            assert len(set(route)) == len(route) - int(sector == 0)
            assert len(visits(route, 1940)) == int(sector == 0)
            lengths.append(len(route) - 1)
    assert (min(lengths), max(lengths)) == (16, 30)


def crossover():
    raw = load("crossover/books.json.gz")
    sides = raw["sides"]
    incoming = {
        u: sorted(peers, reverse=int(u) in raw["descending"])
        for u, peers in sides.items()
    }
    for source in (1940, 2027, 2011, 1835, 1913):
        books = raw["cases"][f"meter/{source}/0/0/0"]
        route = flight(books, sides, incoming, source, (185, 162))
        assert route[-2:] == [417, 160] and books["160"] == "04"
        spans = interior_intervals(route)
        if source == 1940:
            assert len(route) == 31 and not spans
            echo = flight(raw["cases"]["echo/1940/0/0/0"], sides, incoming, source)
            assert echo == route + [417, 320, 1825]
            assert visits(echo, 417) == [29, 31] and visits(echo, 320) == [28, 32]
            assert visits(echo, 1825) == [27, 33]
        else:
            relay = 2000 if source in (2027, 2011) else 1896
            assert len(route) == 30 and spans == [(relay, 3, 9)]


def held():
    packet = load("recurrence/books.json.gz")
    arms = load("recurrence/held.json.gz")
    sides = {u: pair[0] for u, pair in packet["ports"].items()}
    base = {u: pair[1] for u, pair in packet["ports"].items()}
    for side in (0, 1):
        for sample, mark in (("first", 1), ("fourth", 4)):
            for rev in (0, 1):
                arm = arms[f"{sample}/{side}/0/{rev}"]
                incoming = {**base, "1765": arm["gatePriority"]}
                route = flight(arm["books"], sides, incoming, 1357)
                assert route[-4:] == [1712, 1761, 1766, 1765]
                assert visits(route, 1765) == [len(route) - 1]
                assert arm["clockReports"] == {"1765": [mark]}
                hits = visits(route, 1712)
                chain = interior_intervals(route)
                if mark == 1:
                    assert len(route) == len(set(route)) == 7 and hits == [3]
                else:
                    assert hits == ([3, 11, 17, 57], [3, 15, 47, 53])[side]
                n = 0 if mark == 1 else (8, 6)[side]
                assert len(chain) == n
                if side == 1 and mark == 4:
                    assert visits(route, 1353)[2] == 16 and visits(route, 1719)[0] == 46
                    assert hits[1:3] == [15, 47]
                    for relay, left, right in (
                        (1452, 23, 25),
                        (1349, 28, 30),
                        (1368, 37, 39),
                    ):
                        assert visits(route, relay)[:2] == [left, right]
                if not rev:
                    print(side, sample, "payments", len(route) - 1, "intervals", chain)


if __name__ == "__main__":
    aperture()
    crossover()
    held()
    print("Twelve aperture flights, five crossover flights and the 1940 echo verified.")
