"""Replay all branches, then read prices and phase on separate copies."""

from collections import Counter, defaultdict
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
purchase = run_path(str(HERE.parent / "read.py"))["purchase"]
DIGEST = "dcb426629e9f56b076f13e43df2b4ca205030bc8e9c7c30e552460449d3f6eca"


def hexes(logs):
    return {str(u): w.hex() for u, w in logs.items()}


def sample(chart, sites, bank, doors, i, side, n, test, price):
    """Verify each drained pair and the buying trial, away from the live run."""
    stock, hand = bank.copy(), doors.copy()
    pair = sites[i : i + 2]
    assert len(test["stages"]) == n + 1
    for k, page in enumerate(test["stages"]):
        if k:
            stock[pair[side]] += 1
        posts = defaultdict(bytearray)
        while any(stock[u] > 1 for u in pair):
            for u in pair:
                if stock[u] <= 1:
                    continue
                slot = hand[u]
                posts[u].append(slot)
                hand[u] = (slot + 1) % 3
                stock[u] -= 1
                v = chart[u][0][slot]
                stock[v] += 1
                if v >= 0:
                    posts[v].append(3 + chart[v][1].index(u))
        assert all(stock[u] == 1 for u in pair)
        assert hexes(posts) == page
        if not k:
            origin = tuple(hand[u] for u in pair)
    if n == 8:
        assert origin == tuple(hand[u] for u in pair)
    assert ("bill" in test) == price
    if price:
        purchase(chart, stock, hand, (sites[0],), test["bill"])


def replay(chart, sites, key, run):
    p, h, d = sites[:3]
    j, dose = map(int, key)
    stock = Counter({u: 321 if u in (p, h, d) else 1 for u in sites})
    hand = Counter()
    posts = defaultdict(bytearray)
    lane = t = idle = 0
    tests = run["tests"].copy()
    marked = []
    while idle < 2:
        pending = defaultdict(list)
        paid = False
        for u in list(stock):
            if u < 0 or u % 2 != lane:
                continue
            for _ in range(min(3, stock[u] - 1)):
                paid = True
                slot = hand[u]
                posts[u].append(slot)
                hand[u] = (slot + 1) % 3
                stock[u] -= 1
                v = chart[u][0][slot]
                if v < 0:
                    stock[v] += 1
                else:
                    assert v % 2 != lane
                    pending[v].append(chart[v][1].index(u))
        for v, slots in pending.items():
            assert len(slots) == len(set(slots))
            for slot in sorted(slots):
                stock[v] += 1
                posts[v].append(3 + slot)
                if v == p and chart[v][1][slot] == h:
                    t += 1
        if lane == 1 and t in (16, 32, 33):
            marked.append(t)
            for i in (3, 5):
                if dose and (t == 16 or not i <= j < i + 2):
                    continue
                requests = (
                    [(0, 0), (0, 4), (1, 4), (0, 8), (1, 8)] if t == 16 else [(0, 8)]
                )
                for side, n in requests:
                    test = tests.pop(f"{t}.{i}.{side}.{n}")
                    sample(chart, sites, stock, hand, i, side, n, test, t == 16)
            if t == 16:
                stock[sites[j]] += dose
        idle = 0 if paid else idle + 1
        lane = 1 - lane
    assert marked == [16, 32, 33] and not tests
    assert hexes(posts) == run["words"] and stock[-1] == run["loss"]
    assert all(v <= 1 for u, v in stock.items() if u >= 0)


def price(tests, i):
    """Only the number of fresh top-ups on each buyer bill enters here."""

    def count(side, n):
        return tests[f"16.{i}.{side}.{n}"]["bill"]["requests"][0].count("1")

    ref = count(0, 0)
    assert count(1, 4) - count(0, 4) == 1
    return tuple(ref - count(side, 8) for side in (0, 1))


def word(p, test):
    # Omit the initial drain. P's single receipt or silence suffices.
    bits = tuple(int(str(p) in page) for page in test["stages"][1:])
    assert len(bits) == 8 and sum(bits) == 3
    return bits


def rotate(stream, n):
    return stream[n:] + stream[:n]


def phase(zero, seen):
    (index,) = [k for k in range(8) if rotate(zero, k) == seen]
    return index


def signal(run, chart, sites, i):
    """Payments recorded by P in ordinary settlement."""
    p, h = sites[:2]
    groups = bytes.fromhex(run["words"][str(p)]).split(bytes(range(3)))[25:89]
    assert len(groups) == 64
    assert all(g.count(3 + chart[p][1].index(h)) == 1 for g in groups)
    return tuple(int(3 + chart[p][1].index(sites[i]) in g) for g in groups)


def check():
    raw = decompress((HERE / "records.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == DIGEST
    labs = json.loads(raw)
    original = json.loads(decompress((HERE.parent / "books.json.gz").read_bytes()))
    assert [lab["sites"][0] for lab in labs] == [662994, 1728332]
    total = bills = compared = 0
    for lab, old in zip(labs, original, strict=True):
        sites, runs = lab["sites"], lab["runs"]
        assert sites == old["sites"]
        for key, arm in (("00", "free"), ("52", "F"), ("62", "Y")):
            for field in ("words", "loss"):
                assert runs[key][field] == old["runs"][arm][field]
        p = sites[0]
        chart = {int(u): v for u, v in lab["chart"].items()}
        assert set(runs) == {"00", "52", "62"} | {
            f"{j}{n}" for j in range(3, 7) for n in (1, 4)
        }
        for key, run in runs.items():
            replay(chart, sites, key, run)
            total += 1
        for i, speed in ((3, 1), (5, 2)):
            free = runs["00"]
            prices = price(free["tests"], i)
            bills += 5
            assert prices == (3, 1)
            zero = word(p, free["tests"][f"16.{i}.0.8"])
            ordinary = signal(free, chart, sites, i)
            period = 8 // speed
            assert (
                min(k for k in range(1, 9) if rotate(ordinary, k) == ordinary) == period
            )
            # One ordinary fast step sets the possible multipliers.
            candidates = [m for m in range(8) if (2 * m * prices[0]) % 8 == 2]
            assert candidates == [3, 7]
            for key, run in runs.items():
                j, n = map(int, key)
                seen = signal(run, chart, sites, i)
                if n and not i <= j < i + 2:
                    assert seen == ordinary
                    continue
                w = n * prices[j - i] if n else 0
                for t in (32, 33):
                    measured = phase(zero, word(p, run["tests"][f"{t}.{i}.0.8"]))
                    base = (t - 16) * speed
                    assert measured == (base + 3 * w) % 8
                    assert (measured - (base - w)) % 8 == 4 * (n % 2)
                    compared += 1
                delta = 3 * w % 8
                if delta % speed == 0:
                    assert seen == rotate(ordinary, delta // speed)
                else:
                    # P alone aliases odd fast shifts to even shifts in free release.
                    alias = {"51": "54", "61": "62"}[key]
                    assert seen == signal(runs[alias], chart, sites, i)
    assert (total, bills, compared) == (22, 20, 48)
    return total, bills, compared, prices, 3


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(check())
