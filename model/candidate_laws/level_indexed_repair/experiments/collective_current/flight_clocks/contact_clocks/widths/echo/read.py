"""Read the first return in isolated arms and a remote decision from one receipt."""

from collections import Counter, defaultdict
from hashlib import sha256
from itertools import product
from pathlib import Path
import gzip
import json
import runpy

HERE = Path(__file__).resolve().parent
clock = runpy.run_path(str(HERE.parent / "clocks.py"))
DIGESTS = {
    "echo": "9b0a01cee02f03e6a0f11bd83cbd3acd0d2c7eb90b4f9f6b9642fc74ab5ca533",
    "reference": "31e3cfb3ffd8fa32890f35a518ec455c738cfcbfb7a39204b3f0e15354ca390c",
}
ARMS = {11: (14, 18), 5: (16, 8), 3: (6, 12)}
BITS = {11: 16, 5: 1, 3: 4}


def records(name):
    raw = gzip.decompress((HERE / (name + ".json.gz")).read_bytes())
    assert sha256(raw).hexdigest() == DIGESTS[name]
    signal = name == "echo"
    settings = product((11, 5, 3), (1, 2, 3) if signal else (1,), (1, 2, 3),
                       (False, True) if signal else (False,), (1477, 31091),
                       (False, True), ("ordinary", "tag", "silent"))
    for expected, (case, digest, body, reports) in zip(settings, json.loads(raw), strict=True):
        assert tuple(case) == expected and len(digest) == 64
        books = {int(h): row for h, row in body.items()}
        assert len(books) == 38
        yield expected, books, reports


def events(site):
    near, order, words = site
    for word in bytes.fromhex(words):
        slot = word & 7
        assert slot < 6
        if slot < 3:
            yield True, near[slot], word >> 3
        else:
            yield False, order[slot-3], word >> 3


def solo(books, h, centre):
    """Trace the directed path of immediate issues from the first intake."""
    group = clock["subset"](books, clock["ZONES"][h])
    adj, marks, _ = clock["graph"](group)
    node = h, 1
    route = [h]
    assert marks[node] == (1, (0,))
    while True:
        targets = [v for v, _, sign in adj[node] if sign == 1]
        assert len(targets) == 1 and len(route) <= 6
        node = targets[0]
        assert marks[node][1] == (route[-1],)
        route.append(node[0])
        if node[0] == h:
            assert node == (h, 2) and route[1] == centre
            assert len(route) in (3, 5, 7)
            return (len(route)-1)//2


def local(book, arms):
    start, left, right, incoming, following = list(events(book))[:5]
    assert start[:2] == (False, 0)
    assert (left[:2], right[:2]) == tuple((True, a) for a in arms)
    assert not incoming[0] and incoming[1] in arms
    if not following[0]:
        assert {incoming[1], following[1]} == set(arms)
        return 0
    assert following[1] == 0
    return -1 if incoming[1] == arms[0] else 1


def remote(first, stamp, h, tag):
    """Only 0's first incoming contact and its stamp are exposed."""
    assert first[:2] == (False, h) and stamp in (2, 3)
    if stamp == 3:
        return 0
    if not tag:
        return None
    return -1 if first[2] & tag else 1


def audit():
    counts = Counter()
    solo_prefixes = defaultdict(set)
    for name in DIGESTS:
        for (h, k, r, paired, seed, reverse, mode), books, reports in records(name):
            signal = name == "echo"
            if not paired:
                arm = ARMS[h][0 if signal else 1]
                time = solo(books, h, arm)
                assert time == (k if signal else r)
                prefix = bytes.fromhex(books[h][2])[:3]
                assert [x % 8 < 3 for x in prefix] == [False, True, False]
                assert reports[1][:2] == [0, 0]
                solo_prefixes[name, h, seed, reverse, mode].add(prefix)
                counts[name] += 1
                continue
            at_home = local(books[h], ARMS[h])
            launched, receipt = list(events(books[0]))[:2]
            assert launched[:2] == (True, h)
            assert receipt[2] == next(mask for paid, v, mask in events(books[h])
                                      if paid and v == 0)
            tagged = mode == "tag" or (mode == "ordinary" and h != 3)
            at_zero = remote(receipt, reports[0][0], h, BITS[h] if tagged else 0)
            assert at_home == (k > r) - (k < r)
            assert (at_zero == 0) == (at_home == 0)
            counts["coincidence"] += 1
            if tagged:
                assert at_zero == at_home
                counts["ordered"] += 1
                if r == 2:
                    assert 2 + at_zero == k
                    counts["three"] += 1
    assert all(len(s) == 1 for s in solo_prefixes.values())
    return counts


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(audit())
