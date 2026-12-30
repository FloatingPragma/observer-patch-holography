"""First-news comparison including simultaneous-in-the-book alternatives."""

from collections import Counter
from hashlib import sha256
from itertools import groupby, product
import json
import lzma
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
PROOF = run_path(str(HERE / "robust.py"))
LAB = PROOF["LAB"]
DOORS = (8, 19, 21, 38)


def forecast(start, x, y, z):
    if start == 3:
        return 1
    if start == 21:
        return 2
    assert start == 19
    return 2 if x == 8 or (y == 8 and z == 21) else 3


def read(site, pilot):
    """Use the first intake carrying each bit, even when two senders announce it."""
    count = 0
    began = False
    for sent, batch in groupby(LAB["sequence"](site), key=lambda entry: entry[0]):
        if sent:
            continue
        receipts = {v: m for _, v, m in batch}
        if any(m & 16 for m in receipts.values()):
            return count if began else None
        if any(m & 1 for m in receipts.values()):
            began = True
        if began:
            count += pilot in receipts
    return None


def bypasses(chart):
    """Enumerate possible simple routes for bit 16 without using relay 3."""
    def paths(p):
        if p[-1] in (0, 10):
            yield p
        elif len(p) <= 6:
            for v in chart[p[-1]]:
                if v != 3 and v not in p:
                    yield from paths(p + (v,))

    assert list(paths((8,))) == [(8, 21, 38, 23, 10)]
    funded = {3, 5, 23}
    first = {v for h in funded for v in chart[h]}
    assert 8 in first
    assert set(chart[8]) == {3, 19, 21}
    assert set(chart[19]) & first == {8}
    assert set(chart[21]) & first == {8, 38}
    assert all(p % 2 == 1 for p in funded)


def prove(chart):
    local = PROOF["local"](chart)
    bypasses(local)
    frequencies = Counter()
    for targets in product(*(chart[h] for h in DOORS)):
        n = forecast(*targets)
        fixed = dict(zip(DOORS[1:], targets[1:], strict=True))
        arrivals = PROOF["enclose"](local, targets[0], fixed)
        assert PROOF["valid"](arrivals, n, unique=False)
        frequencies[n] += 1
    assert frequencies == {1: 27, 2: 38, 3: 16}
    return frequencies


def check():
    raw = lzma.decompress((HERE / "intakes.json.xz").read_bytes())
    assert sha256(raw).hexdigest() == "54f4f46f928e0ac2fc7cc732fdee2f982d2b946a38fb6eab72af2d860135fe87"
    chart, controls = PROOF["load"]()
    forecasts = prove(chart)
    measured, missed = Counter(), Counter()
    for i, (doors, row) in enumerate(zip(product(range(3), repeat=4), json.loads(raw), strict=True)):
        index, setting, (books, digest) = row
        assert index == i and tuple(setting) == doors and len(bytes.fromhex(digest)) == 32
        sites = LAB["match"](books)
        assert all(books[str(h)][1] == chart[h] for h in sites)
        targets = tuple(chart[h][k] for h, k in zip(DOORS, doors))
        for h, target in zip(DOORS, targets):
            first = next((v for sent, v, _ in sites[h] if sent), None)
            assert first is None or first == target
        pair = tuple(read(books[str(h)], p) for h, p in LAB["CLOCK"].items())
        assert pair[0] == pair[1] == forecast(*targets)
        measured[pair[0]] += 1
        for h, pilot in LAB["CLOCK"].items():
            old = LAB["count"](books[str(h)], pilot)
            if old is None:
                assert h == 10 and PROOF["first_news"](sites[h]) == 23
                missed[pair[0]] += 1
            else:
                assert old[0] == pair[0]
    assert measured == forecasts and missed == {2: 2, 3: 3}
    for key, (books, _) in controls.items():
        assert read(books["0"], 5) == read(books["10"], 23) == LAB["STARTS"].index(int(key.split("/")[0])) + 1
    print("Both readers", measured, "single-entry refusals", missed)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
