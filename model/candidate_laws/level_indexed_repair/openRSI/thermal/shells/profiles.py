"""Compare private turns, exterior histories and proposed readings in PROFILES.md."""

from collections import Counter
from gzip import decompress
from hashlib import sha256
import json
from math import sqrt
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
PLAN = run_path(str(HERE / "acquire_profiles.py"))
Replay = run_path(str(HERE / "shield.py"))["Replay"]
T = run_path(str(HERE / "harmonic.py"))
R = T["R"]
G = R["G"]
DIGEST = "54c4d0f41e831e68d622b5dde138e7aee2b30c70ce61494fc57a5459d0020182"


def pulse(b, links, hand, sink, record, control):
    paid = b.issues.copy()
    u = PLAN["PULSE"]
    path = [u]
    while u in links:
        door = (hand[u] + paid[u]) % 3
        paid[u] += 1
        u = links[u][door]
        path.append(u)
    assert u == sink
    assert PLAN["digest"](b.settle({PLAN["PULSE"]: 1})) == record
    assert b.issues == paid
    visits = {
        v: [i for i, t in enumerate(path) if t == v] for v in (381, 2013, 1122, 1465)
    }
    if control:
        assert len(path) == 103 and not any(visits.values())
    else:
        assert len(path) == 3125 and visits == {
            381: [1601, 1649, 1657],
            2013: [2397],
            1122: [2190, 2192, 2194],
            1465: [2077, 2079, 2081],
        }
    return path


def readings(links, stencil, books):
    triples = T["graph"](links)
    coeff = T["coeff"]()
    for key, paid in books.items():
        scalar = T["lift"](links, triples, coeff, {u: [paid[u]] for u in links})
        clock = scalar[381] - scalar[2013]
        slope = (
            sum(R["complex_at"](t) * scalar[u] for u, t in stencil[1122].items()) / 9
        )
        bend = sum(R["complex_at"](t) * paid[u] for u, t in stencil[1122].items()) / 27
        print(key, clock, slope, bend)
        assert abs(bend - complex(-28 / 9, -2 * sqrt(3) / 27)) < 1e-10
        if key == "north":
            assert abs(clock - 0.09583273) < 1e-7 and abs(slope.imag - 0.0204961) < 1e-7
        else:
            assert (
                abs(clock + 0.09021847) < 1e-7 and abs(slope.imag + 0.00376705) < 1e-7
            )


def timing_control(a, grants, inner, exterior, links, hand, sources):
    # A different redistribution with the same harmonic moments.
    assert 501 in inner and set(links[501]) == {432, 570, 574}
    q = Counter(grants)
    q[501] += 3
    q.subtract(links[501])
    assert min(q.values()) >= 0
    b = Replay(links, hand, sources, False)
    b.settle(q)
    assert b.issues == a.issues + Counter({501: 3})
    assert b.ticks == a.ticks + Counter(links[501])
    assert sum(a.words[u] != b.words[u] for u in exterior) == 255
    assert (a.words[381][11], b.words[381][11]) == (4, 1)
    assert (a.pages[647][8] >> 32, b.pages[647][8] >> 32) == (111, 112)


def check():
    raw = decompress((HERE / "profiles.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == DIGEST
    sources, trials = json.loads(raw)
    sink, links, hand, _, _ = R["read"]()
    stencil, watched, centres, cases = PLAN["design"](G, links)
    neighbours = {v for u in centres for v in links[u]}
    inner = centres | neighbours
    exterior = set(links) - inner
    rim = {v for u in inner for v in links[u]} - inner
    assert sources == [5260, 5240, 16, 4326, 1786]
    assert len(centres) == 60 and len(neighbours) == 85 and len(exterior) == 6281
    assert len(watched) == 16 and len(rim) == 50 and watched <= exterior - rim
    assert 1739 in neighbours and 1229 in exterior
    assert not inner.intersection({0, 5, *sources})
    assert all(u % 2 == 1 for u in neighbours)
    assert len(cases["north"]) == len(cases["south"]) == 29
    books = {}
    for rev, (flag, rows) in zip((False, True), trials, strict=True):
        assert rev == flag and cases.keys() == rows.keys()
        for key, moved in cases.items():
            control = key == "control"
            grants = PLAN["funding"](links, centres, moved, control)
            b = Replay(links, hand, sources, rev)
            first = b.settle(grants)
            record = rows[key]
            assert (
                first if key == "none" or control else PLAN["digest"](first)
            ) == record[0]
            assert len(record) == 1 + (key in ("north", "south", "control"))
            if key == "none":
                a = b
                if not rev:
                    timing_control(a, grants, inner, exterior, links, hand, sources)
                continue
            if control:
                assert (b.ticks[381], b.ticks[2013]) == (155, 156)
                pulse(b, links, hand, sink, record[1], True)
                continue
            assert a.issues == b.issues + Counter({u: 3 for u in moved})
            assert a.ticks == b.ticks + Counter(v for u in moved for v in links[u])
            assert a.mask == b.mask and a.known == b.known and a.phase == b.phase
            assert (a.front, a.direct, a.first, a.offer, a.ack) == (
                b.front,
                b.direct,
                b.first,
                b.offer,
                b.ack,
            )
            assert all(
                a.words[u] == b.words[u] and a.changes[u] == b.changes[u]
                for u in exterior
            )
            assert all(a.pages[u].keys() == b.pages[u].keys() for u in links)
            diff = [
                (u, k)
                for u in links
                for k in a.pages[u]
                if a.pages[u][k] != b.pages[u][k]
            ]
            assert all(k in a.pages[v] for u, k in diff for v in links[u])
            for u, k in diff:
                assert u in neighbours and a.mask[u].bit_count() >= 2
                assert (a.pages[u][k] % (1 << 32)) == u + 1
                assert (
                    a.pages[u][k] - b.pages[u][k]
                    == len(moved.intersection(links[u])) << 32
                )
            transient = {u for u in exterior if a.incoming[u] != b.incoming[u]}
            assert transient <= rim
            if key == "all":
                assert (
                    {u for u, _ in diff} == neighbours
                    and len(diff) == 85
                    and transient == rim
                )
                continue
            assert [b.ticks[u] for u in (381, 2013, 1122, 1465)] == [152, 156, 185, 114]
            assert sum(b.issues.values()) == 117626
            assert books.setdefault(key, b.issues.copy()) == b.issues
            path = pulse(b, links, hand, sink, record[1], False)
            if key == "north":
                north = b
                expected = path
            else:
                assert expected == path
                assert all(
                    north.words[u] == b.words[u] and north.changes[u] == b.changes[u]
                    for u in exterior
                )
                assert all(north.incoming[u] == b.incoming[u] for u in exterior - rim)
    readings(links, stencil, books)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
