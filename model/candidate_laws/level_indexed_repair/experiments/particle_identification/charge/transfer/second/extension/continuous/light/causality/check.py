"""Read both circulation records, verify shortest paths and count unavoidable deposits."""

from collections import Counter, defaultdict
from functools import cache
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
L = run_path(str(HERE.parent / "read.py"))
P, load, Y = L["OPT"], L["load"], L["Y"]
chart, working = P["neighbours"], P["working"]
G = P["GEOM"]
EXITS = (32674328, 33360900, 33360898)
SOURCES = {2035, 2037, 2038, 2042, 2044, 2047}
READY = {2035, 2038}


@cache
def coordinates(u):
    # The checked sites lie in the innermost 4096-unit corner of faces 0–4.
    face, h = divmod(u // 2, 4**202)
    assert G["faces"][face][0] == 0 and h < 4**12
    a, b, c = (0, 0), (4096, 0), (0, 4096)
    for j in range(11, -1, -1):
        ab = ((a[0] + b[0]) // 2, (a[1] + b[1]) // 2)
        bc = ((b[0] + c[0]) // 2, (b[1] + c[1]) // 2)
        ca = ((c[0] + a[0]) // 2, (c[1] + a[1]) // 2)
        a, b, c = ((a, ab, ca), (b, bc, ab), (c, ca, bc), (ab, bc, ca))[
            (h >> (2 * j)) & 3
        ]
    x = min(a[0], b[0], c[0])
    y = min(a[1], b[1], c[1])
    d = a[0] + b[0] + c[0] - 3 * x - 1
    assert d in (0, 1) and b[1] + a[1] + c[1] - 3 * y - 1 == d
    return 2 * (x + y) + d, (u + d) % 2, face, abs(x - y)


def radius(u):
    return coordinates(u)[0]


def inward(start):
    """Produce a shortest working path in face zero. Prefer the middle of the sector."""
    chain = [start]
    dead = set()
    while radius(chain[-1]):
        v = chain[-1]
        for w in sorted(chart(v), key=lambda u: coordinates(u)[3]):
            if w not in dead and working(w) and radius(w) == radius(v) - 1:
                chain.append(w)
                break
        else:
            dead.add(chain.pop())
            assert chain
    assert chain[-1] in (0, 1) and len(chain) == radius(start) + 1
    return chain


def geometry():
    # One circuit around the vertex takes register 0 to 1, the other lane.
    assert {j for j, f in enumerate(G["faces"]) if 0 in f} == set(range(5))
    bridge = [2 * f * 4**202 + i % 2 for i, f in enumerate((0, 1, 3, 4, 2, 0))]
    assert all(working(u) for u in bridge)
    assert all(v in chart(u) for u, v in zip(bridge, bridge[1:]))
    assert all(coordinates(u)[1:3] == (0, 0) for u in SOURCES)
    assert min((radius(u), u) for u in SOURCES) == (39, 2037)
    assert min((radius(u), u) for u in READY) == (40, 2038)
    for u, d in zip((Y, *EXITS, P["T"]), (5160, 5159, 5165, 5163, 5155), strict=True):
        assert coordinates(u)[1:3] == (1, 0)
        suffix = inward(u)
        for source, expected in ((2037, d), (2038, d + 1)):
            path = inward(source) + bridge[1:-1] + suffix[::-1]
            assert len(path) == expected + 1
            assert all(working(v) and w in chart(v) for v, w in zip(path, path[1:]))
        print(u, "working distance to differing books and ready doors", d, d + 1)


def face_hands(turn, arm):
    cut = L["OLD"]["runs"][f"{turn}/{arm}"][0]
    result = {}
    for site in SOURCES:
        experiment = cut["doorReports"][str(site)]
        P["FIELD"]["tickets"](experiment, L["OLD"]["rosters"])
        result[site] = next(w for w in bytes.fromhex(experiment[str(site)]) if w < 3)
    return result


def compare(a, b):
    assert {int(u) for u in a.keys() | b.keys() if a.get(u) != b.get(u)} == SOURCES
    hands = []
    lengths = []
    for turn, book in ((1, a), (-1, b)):
        assert not {"0", "7"}.intersection(book)
        assert all(w < 6 for raw in book.values() for w in bytes.fromhex(raw))
        length = sum(w < 3 for raw in book.values() for w in bytes.fromhex(raw))
        lengths.append(length)
        h = face_hands(turn, "blank")
        for u in SOURCES:
            words = bytes.fromhex(book.get(str(u), ""))
            # No difference in local stock after a through-payment or silence.
            assert sum(1 if w < 3 else -1 for w in words) == 0
            for w in words:
                if w < 3:
                    assert h[u] == w
                    h[u] = (w + 1) % 3
        assert h == face_hands(turn, "flight")
        hands.append(h)
    assert lengths[1] == lengths[0] + 2
    assert {u for u in SOURCES if hands[0][u] != hands[1][u]} == READY
    assert [hands[i][2038] for i in range(2)] == [2, 0]


def records():
    assert G["door"](202, 0, 1)[0] == 7
    data = load(HERE.parent / "books.json.gz")
    pairs = 0
    for key, (fill, catch, tail) in data["rows"].items():
        turn, rail, mode, _, _ = key.split("/")
        if turn != "1" or mode != "shot":
            continue
        assert [fill, catch, tail] == data["rows"]["-" + key]
        for part in (fill, catch, tail):
            assert all(w < 6 for raw in part.values() for w in bytes.fromhex(raw))
            assert not ({"0", "7"} | set(map(str, SOURCES))).intersection(part)
        pairs += 1
    assert pairs == 14
    for rail in (0, 1):
        a, b = (data["heads"][f"{t}/{rail}/shot"] for t in (1, -1))
        compare(a, b)
        for t, h in ((1, a), (-1, b)):
            route = L["incident"](t, rail, "shot")
            assert route.count(Y) == 1 and route[-1] == Y
            tail = data["rows"][f"{t}/{rail}/shot/{L['IN']}/{L['S'][0]}"][2]
            assert h.keys().isdisjoint(tail)
            assert L["route"](h | tail, 1940)[: len(route)] == route
    old = load(P["HERE"] / "held.json.gz")
    for payee in (P["A"], P["B"]):
        for sign in (-1, 0, 1):
            a, b = (
                old[str(payee)]["trials"][f"{t}/{sign}/flight"]["science"]
                for t in (1, -1)
            )
            for h in (a, b):
                assert P["path_of"](h, 1940)[-3:-1] == [payee, P["T"]]
            compare(a, b)
    print("14 matched catch pairs and six original target pairs.")


def bands():
    # On the occupied-guide-only mounting the intermediate shells contain
    # only these paid guide sites. Include both prepared branches in the check.
    guide = L["GUIDE"]
    assert len(guide) == len(set(guide))
    assert max(radius(int(u)) for u in L["OLD"]["rosters"]) < 45
    other = set(
        map(
            int,
            load(HERE.parent / "books.json.gz")["panels"][f"{L['IN']}/{L['S'][0]}"][0],
        )
    )
    assert len(other) == 31 and other.issuperset({Y, *EXITS})
    assert all(coordinates(u)[1:3] == (1, 0) for u in other)
    assert min(radius(u) for u in other | {33363992}) >= 5115
    assert min(radius(u) for a in L["RAILS"] for u in a) >= 5113
    assert radius(guide[-1]) > 5112
    sides = defaultdict(list)
    for u, v in zip(guide, guide[1:]):
        sides[radius(u)].append(chart(u)[(chart(u).index(v) + 1) % 3])
    residents = set(guide)
    gates = Counter()
    bounds = range(45, 5112, 2)
    for low in bounds:
        pair = (low, low + 1)
        assert all(len(sides[r]) == 1 for r in pair)
        compulsory = [
            r
            for r in pair
            if all(w not in residents and radius(w) in pair for w in sides[r])
        ]
        assert compulsory
        gates[compulsory[0] - low] += 1
    assert gates == {0: 1294, 1: 1240}
    for start, cost in ((5115, 6431384), (5116, 6433919)):
        assert sum(start - r - 1 for r in bounds) + start + 5 + 40 == cost
    assert 6433919 + radius(Y) + 5 + 40 == 6439080
    print("Layers forcing a deposit", gates, "minimum extra grants", len(bounds) + 1)


if __name__ == "__main__":
    assert __debug__
    geometry()
    records()
    bands()
