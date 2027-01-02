"""Verify 4300's first response. See FIRST_RESPONSE.md."""

from collections import Counter
from gzip import decompress
from hashlib import sha256
from json import loads
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
W = 4300
B = 4720
C = run_path(str(HERE / "common_rates.py"))


def load(name, digest):
    raw = decompress((HERE / name).read_bytes())
    assert sha256(raw).hexdigest() == digest
    return loads(raw)


def inputs():
    sink, links, hand, book = C["N"]["read"]()
    paths = {p[0]: p for p in load("common_rates.json.gz", C["DIGEST"])}
    assert len(paths) == 520 and sum(map(len, paths.values())) == 229132
    matched = []
    for trials in load(
        "relay_pair.json.gz", run_path(str(HERE / "relay_pair.py"))["DIGEST"]
    ):
        records = {h: {u: (s, t) for u, s, t in rows} for h, rows in trials}
        assert len(records) == 43
        matched.append(
            sorted(h for h in records if records[h].get(W) == records[3892][W])
        )
        assert records[3892][W] == records[3894][W]
    assert len(matched) == 2 and matched[0] == matched[1] and len(matched[0]) == 21
    return sink, links, hand, book, paths, matched[0]


DIGEST = "f58751f2ecfd73b3fb9630d3c5778d86dd170d649a37e830917235483879fb5e"


def all_launches(sink, links, hand, book, paths):
    # Check the domain independently of the old two-station filter.
    doors = {u: (hand[u] + sum(row[:3])) % 3 for u, row in book.items()}
    assert len(links) == 6426 and doors[W] == 1 and links[W] == [4095, 4511, 4097]
    seen = set()
    for home in links:
        if home in (W, 5170, B):
            continue
        u = home
        turns = {}
        p = []
        while u != sink:
            p.append(u)
            j = turns.get(u, doors[u])
            turns[u] = (j + 1) % 3
            u = links[u][j]
        if W in p:
            assert paths[home] == p
            seen.add(home)
    assert len(seen) == 504 and seen == {
        h for h, p in paths.items() if h != W and W in p
    }
    return seen


def classify(paths, seen, panel):
    by_gap = {}
    targets = Counter()
    for h in seen:
        p = paths[h]
        i = p.index(W)
        j = p.index(W, i + 1)
        g = j - i
        a, b = p[1:i].count(5170), p[1:i].count(B)
        targets[p[i - 1], g, a, b] += 1
        assert by_gap.setdefault(g, p[i : j + 1]) == p[i : j + 1]
        if p[i - 1] == 4095:
            assert p[j : j + 3] == [W, 4097, W]
    assert targets == {
        (4095, 2, 3, 3): 162,
        (4095, 2, 3, 4): 3,
        (4511, 12, 3, 3): 10,
        (4511, 12, 4, 3): 10,
        (4095, 48, 0, 0): 302,
        (4097, 48, 0, 0): 17,
    }
    reports = Counter()
    for h in seen:
        p = paths[h]
        i = p.index(W)
        r = p.index(4511, 1)  # A launch at 4511 is not its first receipt.
        first = p[r - 1]
        assert (first == 4726) == (r < i) == (p[1:i].count(B) >= 3)
        assert first == 4726 or (first == W and r == i + 1)
        prediction = 48 if first == W else (12 if p[i - 1] == 4511 else 2)
        assert prediction == p.index(W, i + 1) - i
        reports[first] += 1
    assert reports == {4726: 185, W: 319}
    assert by_gap[2] == [W, 4511, W]
    for g, counts in [(2, (0, 0)), (12, (0, 1)), (48, (3, 3))]:
        p = by_gap[g]
        assert (p.count(5170), p.count(B)) == counts
    long_path = by_gap[48]
    assert long_path[1] == long_path[-2] == 4511
    extra = list(zip(long_path[1:-2], long_path[2:-1], strict=True))
    assert len(set(extra)) == len(extra) == 46
    assert not {W, 4097}.intersection(long_path[1:-1])
    assert set(panel) <= seen
    assert all(paths[h][paths[h].index(W) - 1] == 4095 for h in panel)


def check():
    sink, links, hand, book, paths, panel = inputs()
    seen = all_launches(sink, links, hand, book, paths)
    classify(paths, seen, panel)
    assert [sum(book[u][3:]) for u in (W, 5170, B, 4511)] == [370, 215, 329, 316]
    records = load("first_response.json.gz", DIGEST)
    assert len(records) == 2
    for rev, (flag, runs, controls) in enumerate(records):
        assert flag == rev and len(runs) == len(seen) and {h for h, _ in runs} == seen

        def decode(u, s):
            slots = sorted(links[u], reverse=flag)
            return [v - 248 if v <= 250 else slots[v - 251] for v in bytes.fromhex(s)]

        # Doors 0..2 are issues. The other values are payer identities.
        assert min(links[W] + links[B]) > 2
        counts = Counter()
        for h, s in runs:
            first, door, next_mark = decode(W, s)
            p = paths[h]
            i = p.index(W)
            assert first == p[i - 1] and door == 1
            j = p.index(W, i + 1)
            assert next_mark == (4511 if j == i + 2 else 2)
            forecast = 2 if next_mark == 4511 else (12 if first == 4511 else 48)
            assert j - i == forecast
            yes = next_mark == 4511 or first == 4511
            for u in (5170, B):
                assert p[1:i].count(u) >= 3 if yes else u not in p[1:i]
            if h in panel:
                counts[yes] += 1
        assert counts == {False: 5, True: 16}
        controls_check(paths, panel, controls, decode)
    print("All 504 triggers, 185 prior triples and 319 empty pairs, both priorities.")


def controls_check(paths, panel, records, decode):
    control = {(u, h): decode(u, s) for u, h, s in records}
    assert len(control) == len(records) == 25
    for h in panel:
        p = paths[h]
        i = p.index(W)
        assert control[W, h][:2] == [1, 4511 if p[i + 2] == W else 4095]
    # Preloading at 4720 fails to distinguish one X/Y pair. Another
    # pair is distinguishable, so the control isn't always silent.
    assert C["N"]["order"](paths[3142]) == C["N"]["Y"]
    for h in (6114, 5873):
        assert C["N"]["order"](paths[h]) == C["N"]["X"]
    assert control[B, 3142] == control[B, 6114] == control[B, 3323][:13]
    assert control[B, 3142][7] == 4505 and control[B, 5873][7] == 4509
    assert control[B, 3142][:7] == control[B, 5873][:7]


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
