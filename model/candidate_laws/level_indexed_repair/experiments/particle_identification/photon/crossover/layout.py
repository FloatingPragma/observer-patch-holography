"""Join the paid prefixes of the two archival preparations at a physical outlet."""

from collections import deque
from functools import cache
from pathlib import Path
import gzip
import json
import random
import sys

HERE = Path(__file__).resolve().parent
PARTICLES = HERE.parents[1]
sys.path.insert(0, str(PARTICLES))
from sphere202 import distances, peers

DONORS = (2027, 2011, 1835, 1913)
OLD_OPTICAL = HERE.parent / "angular_aperture" / "books.json.gz"
OLD_GUIDE = PARTICLES / "energy" / "guide_balance" / "books.json.gz"


def ordered(books, source):
    issues = {
        int(u): deque(peers(int(u))[w] for w in bytes.fromhex(words) if w < 3)
        for u, words in books.items()
    }
    path = [source]
    while issues.get(path[-1]):
        path.append(issues[path[-1]].popleft())
    assert all(not v for v in issues.values())
    return path


@cache
def apparatus():
    archive = json.load(gzip.open(OLD_OPTICAL))
    old = dict(archive["books"]["5/1/open"])
    assert old.pop("167") == "02" and old["160"] == "0403"
    old["160"] = "04"
    photon = ordered(old, 1940)
    assert (
        len(photon) == 31
        and photon[-2:] == [417, 160]
        and len(set(photon)) == len(photon)
    )
    guide = json.load(gzip.open(OLD_GUIDE))["short"]["cases"]
    matter = {}
    first = {}
    for u in DONORS:
        (r,) = [v for v in guide.values() if v["funding"] == [[u]]]
        matter[u] = ordered(r["pages"], u)
        assert len(matter[u]) == 19 and matter[u][-1] == 1841
        for name, book in r["pages"].items():
            ops = [w for w in bytes.fromhex(book) if w < 3]
            if ops:
                assert ops[0] == first.setdefault(int(name), ops[0])
                assert ops == [(ops[0] + j) % 3 for j in range(len(ops))]
    used = {u for path in matter.values() for u in path}
    assert not used & set(photon)
    pool = {2 * h + i for h in distances(15) for i in (0, 1)}
    forbidden = used | {160, 167, 162, 164, 185}
    assert set(photon) | used <= pool

    def connect(path):
        u = path[-1]
        if u in photon:
            rest = photon[photon.index(u) + 1 :]
            if len(rest) + len(path) == 12 and len(rest) >= 1:
                return path + rest
            return None
        if len(path) >= 11:
            return None
        for v in peers(u):
            if v not in forbidden and v in pool and v not in path:
                answer = connect(path + [v])
                if answer is not None:
                    return answer

    joined = connect([1841])
    assert joined is not None, "No shared 30-service arrival"
    occupied = used | set(photon) | set(joined) | {162, 185}
    # Route the pilot to 160 through 164 and 167. After this payment 167's
    # next native side faces the fresh task witness 162 for either arrival order.
    rng = random.Random(19)
    for _ in range(10000):
        pilot = [160, 167, 164]
        while len(pilot) < 33:
            options = [
                v for v in peers(pilot[-1]) if v in pool - occupied and v not in pilot
            ]
            if not options:
                break
            pilot.append(rng.choice(options))
        if len(pilot) == 33:
            break
    assert len(pilot) == 33
    assert set(pilot[1:]).isdisjoint(occupied)
    return dict(
        photon=photon, matter=matter, joining=joined, pilot=pilot, donor_hands=first
    )


if __name__ == "__main__":
    a = apparatus()
    print(a["joining"], a["pilot"])
